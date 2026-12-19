// The editor's logic, without a browser: node --test tests/editor.test.mjs
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import test from "node:test";
import { CLUSTERED, Doc, FAMILIES, PLAIN, SWITCHING, addRegime, applyFit, assume, describe, emptyStudy, layout, move, movement, pick, removeRegime, typical } from "../apps/web/model.js";
import { BranchKind, Quantity } from "../apps/web/schema.js";
import { create, decode, encode } from "../apps/web/wire.js";

const example = () => decode("Study", new Uint8Array(readFileSync(new URL("../apps/web/examples/nine-bus.pgstudy", import.meta.url))));

test("a study survives encoding", () => {
  const s = example();
  assert.equal(s.buses.length, 9);
  assert.deepEqual(decode("Study", encode("Study", s)), s);
  assert.throws(() => encode("Bus", create("Bus", { x: "3" })));
  assert.throws(() => encode("Bus", create("Bus", { id: 1.5 })));
  const bytes = encode("Study", s);
  assert.throws(() => decode("Study", bytes.subarray(0, bytes.length - 1)));
});

test("lists of text survive encoding", () => {
  const r = create("FitResult", { columns: ["wind", "", "Zürich °C"], units: [create("WornUnit"), create("WornUnit", { name: "T1", life: [1, Infinity] })], seen: [0.5, 0] });
  assert.deepEqual(decode("FitResult", encode("FitResult", r)), r);
});

test("undo and redo return the exact study", () => {
  const doc = new Doc(example()), before = JSON.stringify(doc.study);
  const bus = doc.addBus(1, 2);
  doc.commit();
  doc.addBranch(1, bus.id, BranchKind.LINE);
  doc.commit();
  const after = JSON.stringify(doc.study);
  doc.undo(); doc.undo(); doc.undo();
  assert.equal(JSON.stringify(doc.study), before);
  doc.redo(); doc.redo();
  assert.equal(JSON.stringify(doc.study), after);
});

test("deleting removes everything that refers to the element", () => {
  const doc = new Doc(example());
  doc.study.targets.push(create("Condition", { quantity: Quantity.BRANCH_LOADING, element: 2 }));
  doc.commit();
  doc.select(["bus:5", "branch:1"]);
  doc.remove(["bus:5"]);
  const s = doc.study;
  assert.ok(!s.branches.some((b) => b.from_bus === 5 || b.to_bus === 5));
  assert.ok(!s.loads.some((l) => l.bus === 5));
  assert.equal(s.targets.length, 2);
  assert.deepEqual([...doc.selection], ["branch:1"]);
  doc.remove(["driver:1"]);
  assert.equal(s.givens.length + s.correlations.length, 0);
  for (const b of s.branches) assert.ok(b.thermal.ambient_driver !== 1 && ![...b.rating_effects, ...b.reliability.effects].some((e) => e.driver === 1));
});

test("drawings connect to their buses and can be picked", () => {
  const s = example(), shape = layout(s);
  assert.equal(shape.branches.length, 9);
  for (const b of shape.branches) {
    const branch = s.branches.find((x) => x.id === b.id);
    for (const [end, id] of [[b.points[0], branch.from_bus], [b.points.at(-1), branch.to_bus]]) {
      const bar = shape.buses.find((x) => x.id === id);
      assert.ok(Math.abs(end[0] - bar.x) <= bar.half && end[1] === bar.y);
    }
    const [p, q] = b.points;
    assert.match(pick(shape, (p[0] + q[0]) / 2, p[1] + (q[1] - p[1]) * 0.6, 0.1) ?? "", /^branch:/);
  }
  assert.equal(pick(shape, s.generators[0].x, s.generators[0].y, 0), "generator:1");
  assert.equal(pick(shape, -100, -100, 1), null);
});

test("conditions read as sentences", () => {
  const doc = new Doc(example());
  assert.equal(describe(doc, doc.study.givens[0]), "Temperature ≤ -15 °C at some point");
  assert.equal(describe(doc, create("Condition", { quantity: Quantity.BRANCH_LOADING, element: 1, threshold: 1.2 })), "line loading of T1-4 ≥ 120% at some point");
  const voltage = create("Condition", { quantity: Quantity.BUS_VOLTAGE, element: 5, comparison: 1, threshold: 0.9 });
  assert.equal(describe(new Doc(example()), voltage), "voltage of Bus 5 ≤ 0.9 pu at some point");
  assert.equal(describe(new Doc(example()), create("Condition", { quantity: Quantity.VOLTAGE_COLLAPSE, threshold: 1 })), "voltage collapse at some point");
});

test("a range reads as a sentence", () => {
  const c = create("Condition", { quantity: Quantity.BRANCH_LOADING, element: 1, comparison: 2, threshold: 0.5, upper: 1 });
  assert.equal(describe(new Doc(example()), c), "line loading of T1-4 between 50 and 100% at some point");
});

test("changing the distribution of a driver keeps its centre", () => {
  for (const start of [8, -9]) for (const family of Object.keys(FAMILIES).map(Number).filter((f) => f !== 8)) {
    const d = create("Driver", { mean: start, sigma: 3 });
    assume(d, family);
    assert.ok(Math.abs(typical(d) - start) < 0.6, `${FAMILIES[family].label}: ${typical(d)}`);
    assert.ok(family === 0 || d.distribution.scale > 0);
    assume(d, 0);
    assert.ok(Math.abs(d.mean - start) < 0.6 && d.sigma === 3 && d.distribution.family === 0);
  }
});

test("drivers keep in step with the regimes of the study", () => {
  const s = emptyStudy(), [d] = s.drivers, is = (n) => create("Condition", { quantity: Quantity.REGIME, comparison: 2, threshold: n, upper: n });
  move(s, d, SWITCHING);
  assert.deepEqual([movement(d), s.regimes.length, d.regimes.length, d.regimes[0].sigma], [SWITCHING, 2, 2, d.sigma]);
  addRegime(s);
  assert.equal(d.regimes.length, 3);
  s.targets = [is(2), is(3)];
  s.start_regime = 3;
  assert.equal(describe({ study: s, find() {} }, s.targets[1]), "the regime is Regime 3 at some point");
  removeRegime(s, 1);
  assert.deepEqual([d.regimes.length, s.start_regime, s.targets.map((c) => [c.threshold, c.upper])], [2, 2, [[2, 2]]]);
  s.regimes.forEach((r, i) => { r.next = i ? [0.3, 0.7] : [0.8, 0.2]; });
  s.regime_hours = 24;
  addRegime(s);
  for (const r of s.regimes) assert.equal(r.next.length, 3);
  move(s, d, CLUSTERED);
  assert.deepEqual([movement(d), d.regimes.length, d.garch.hours], [CLUSTERED, 0, s.run.hours_per_step]);
  move(s, d, PLAIN);
  assert.equal(movement(d), PLAIN);
});

test("a fit with regimes replaces those of the study", () => {
  const s = emptyStudy(), [d] = s.drivers, other = create("Driver", { id: 2, name: "Wind" });
  s.drivers.push(other);
  move(s, other, SWITCHING);
  const fit = create("FitResult", { driver: create("Driver", { mean: 7, regimes: [1, 2, 3].map((level) => create("DriverRegime", { level })) }), regimes: [1, 2, 3].map(() => create("Regime", { next: [1, 1, 1] })), regime_hours: 24 });
  assert.deepEqual(applyFit(s, d, fit), [other]);
  assert.deepEqual([s.regimes.length, s.regime_hours, d.mean, d.name, d.regimes.length, other.regimes.length], [3, 24, 7, "Temperature", 3, 0]);
});

test("a new study is complete enough to run once it has a network", () => {
  const s = emptyStudy();
  assert.ok(s.run.scenarios && s.run.steps && s.run.hours_per_step && s.targets.length && s.drivers.length);
});
