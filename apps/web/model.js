// The study being edited: undo, selection, editing operations and diagram geometry. No DOM here.
import { BranchKind, Comparison, Family, Quantity, Side, When } from "./schema.js";
import { create } from "./wire.js";

export const KINDS = { bus: "buses", branch: "branches", generator: "generators", load: "loads", driver: "drivers" };
const UNDO_LIMIT = 200;

export function emptyStudy() {
  const s = create("Study", { name: "Untitled study" });
  Object.assign(s.run, { scenarios: 20000, steps: 24, hours_per_step: 1, seed: 1 });
  s.drivers.push(create("Driver", { id: 1, name: "Temperature", unit: "°C", mean: 5, daily_swing: 4, peak_hour: 15, sigma: 5, reversion_hours: 48 }));
  s.targets.push(create("Condition", { quantity: Quantity.UNSERVED_MW, threshold: 1 }));
  return s;
}

export class Doc extends EventTarget {
  constructor(study) {
    super();
    this.load(study);
  }
  load(study) {
    this.study = study;
    this.past = [];
    this.future = [];
    this.saved = JSON.stringify(study);
    this.selection = new Set();
    this.changed(true);
  }
  /** Record an edit that has already been made. `structural` edits redraw the forms. */
  commit(structural = true) {
    const now = JSON.stringify(this.study);
    if (now === this.saved) return;
    this.past.push(this.saved);
    if (this.past.length > UNDO_LIMIT) this.past.shift();
    this.future = [];
    this.saved = now;
    this.changed(structural);
  }
  step(from, to) {
    if (!from.length) return;
    to.push(this.saved);
    this.saved = from.pop();
    this.study = JSON.parse(this.saved);
    this.selection = new Set([...this.selection].filter((k) => this.get(k)));
    this.changed(true);
  }
  undo() { this.step(this.past, this.future); }
  redo() { this.step(this.future, this.past); }
  changed(structural) { this.dispatchEvent(new CustomEvent("change", { detail: { structural } })); }
  select(keys) {
    this.selection = new Set(keys);
    this.dispatchEvent(new Event("select"));
  }
  get(key) {
    const [kind, id] = key.split(":");
    return this.find(kind, +id);
  }
  find(kind, id) { return this.study[KINDS[kind]].find((e) => e.id === id); }

  add(kind, values) {
    const type = { bus: "Bus", branch: "Branch", generator: "Generator", load: "Load", driver: "Driver" }[kind];
    const list = this.study[KINDS[kind]];
    // Ids are not reused while any remain in this session's undo history, so old references stay unambiguous.
    const id = Math.max(0, ...list.map((e) => e.id)) + 1;
    const item = create(type, { id, ...values });
    list.push(item);
    return item;
  }
  addBus(x, y) {
    const b = this.add("bus", { x, y, base_kv: 230 });
    b.name = `Bus ${b.id}`;
    return b;
  }
  addGenerator(bus, x, y) {
    const g = this.add("generator", { bus, x, y, capacity_mw: 100 });
    g.name = `G${g.id}`;
    Object.assign(g.reliability, { failures_per_year: 8, repair_hours: 40 });
    return g;
  }
  addLoad(bus, x, y) {
    const l = this.add("load", { bus, x, y, demand_mw: 50, daily_swing: 0.1, peak_hour: 18 });
    l.name = `Load ${l.id}`;
    return l;
  }
  addBranch(from, to, kind) {
    const transformer = kind === BranchKind.TRANSFORMER;
    const b = this.add("branch", { kind, from_bus: from, to_bus: to, reactance_pu: transformer ? 0.06 : 0.1, rating_mw: 150 });
    b.name = `${transformer ? "T" : "L"}${from}-${to}`;
    Object.assign(b.reliability, transformer ? { failures_per_year: 0.1, repair_hours: 200 } : { failures_per_year: 1, repair_hours: 12 });
    Object.assign(b.thermal, transformer ? { ambient_c: 20, rise_c: 65, tau_hours: 3.5, exponent: 1.6 } : { ambient_c: 20, rise_c: 50, tau_hours: 0.25, exponent: 2 });
    return b;
  }
  /** Remove elements and everything that refers to them. */
  remove(keys) {
    const s = this.study, gone = new Set(keys);
    const has = (kind, id) => gone.has(`${kind}:${id}`);
    for (const b of s.branches) if (has("bus", b.from_bus) || has("bus", b.to_bus)) gone.add(`branch:${b.id}`);
    for (const g of s.generators) if (has("bus", g.bus)) gone.add(`generator:${g.id}`);
    for (const l of s.loads) if (has("bus", l.bus)) gone.add(`load:${l.id}`);
    for (const [kind, list] of Object.entries(KINDS)) s[list] = s[list].filter((e) => !has(kind, e.id));
    const keepCondition = (c) => !c.element || !has(QUANTITIES[c.quantity].kind, c.element);
    s.targets = s.targets.filter(keepCondition);
    s.givens = s.givens.filter(keepCondition);
    s.correlations = s.correlations.filter((c) => !has("driver", c.a) && !has("driver", c.b));
    const keep = (effects) => effects.filter((e) => !has("driver", e.driver));
    for (const b of s.branches) {
      b.rating_effects = keep(b.rating_effects);
      if (has("driver", b.thermal.ambient_driver)) b.thermal.ambient_driver = 0;
    }
    for (const g of s.generators) g.capacity_effects = keep(g.capacity_effects);
    for (const l of s.loads) l.demand_effects = keep(l.demand_effects);
    for (const e of [...s.branches, ...s.generators]) e.reliability.effects = keep(e.reliability.effects);
    this.selection = new Set([...this.selection].filter((k) => !gone.has(k)));
    this.commit();
  }
}

// --- words ---------------------------------------------------------------------------------------

export const QUANTITIES = {
  [Quantity.BRANCH_LOADING]: { label: "Line loading", kind: "branch", unit: "%", scale: 100 },
  [Quantity.BRANCH_TEMPERATURE]: { label: "Line or transformer temperature", kind: "branch", unit: "°C" },
  [Quantity.BRANCH_OUT]: { label: "Line or transformer is out", kind: "branch", flag: true },
  [Quantity.GENERATOR_OUT]: { label: "Generator is out", kind: "generator", flag: true },
  [Quantity.GENERATORS_OUT]: { label: "Number of generators out" },
  [Quantity.BRANCHES_OUT]: { label: "Number of lines out" },
  [Quantity.UNSERVED_MW]: { label: "Unserved load", kind: "bus", optional: "the whole system", unit: "MW" },
  [Quantity.DRIVER_VALUE]: { label: "Weather or other driver", kind: "driver" },
  [Quantity.GENERATOR_WEAR]: { label: "Generator wear", kind: "generator" },
  [Quantity.BRANCH_WEAR]: { label: "Line wear", kind: "branch" },
  [Quantity.BUS_VOLTAGE]: { label: "Voltage", kind: "bus", optional: "the lowest bus", unit: "pu", ac: true },
  [Quantity.VOLTAGE_COLLAPSE]: { label: "Voltage collapse", ac: true, happens: true },
  [Quantity.REGIME]: { label: "Weather regime", regime: true },
};
export const WHEN = { [When.ANY_STEP]: "at some point", [When.EVERY_STEP]: "the whole time", [When.LAST_STEP]: "at the end" };

/** Whether a condition needs the AC power flow. */
export const usesVoltage = (c) => Boolean(QUANTITIES[c.quantity].ac);

export function describe(doc, c) {
  const q = QUANTITIES[c.quantity], item = c.element ? doc.find(q.kind, c.element) : null;
  const name = item ? item.name : c.element ? "a deleted element" : "";
  const unit = c.quantity === Quantity.DRIVER_VALUE ? item?.unit ?? "" : q.unit ?? "";
  if (q.regime) return `the regime is ${doc.study.regimes[c.threshold - 1]?.name ?? "a deleted one"} ${WHEN[c.when]}`;
  if (q.happens) return `${c.comparison === Comparison.AT_LEAST ? "" : "no "}${q.label.toLowerCase()} ${WHEN[c.when]}`;
  if (q.flag) return `${name} is ${c.comparison === Comparison.AT_LEAST ? "out" : "in service"} ${WHEN[c.when]}`;
  const number = (v) => String(+(v * (q.scale ?? 1)).toPrecision(6));
  const value = c.comparison === Comparison.BETWEEN ? `between ${number(c.threshold)} and ${number(c.upper)}` : `${c.comparison === Comparison.AT_LEAST ? "≥" : "≤"} ${number(c.threshold)}`;
  const subject = c.quantity === Quantity.DRIVER_VALUE ? name : name ? `${q.label.toLowerCase()} of ${name}` : q.label.toLowerCase();
  return `${subject} ${value}${unit === "%" || !unit ? unit : " " + unit} ${WHEN[c.when]}`;
}

// --- how drivers move -----------------------------------------------------------------------------------

export const PLAIN = 0, SWITCHING = 1, CLUSTERED = 2, MAX_REGIMES = 8;
export const movement = (d) => d.regimes.length ? SWITCHING : d.garch.alpha || d.garch.beta || d.garch.gamma ? CLUSTERED : PLAIN;
/** Change how a driver moves, starting from about the same spread. A study without regimes gets two. */
export function move(study, d, kind) {
  if (kind === movement(d)) return;
  if (d.distribution.family !== Family.NORMAL) assume(d, Family.NORMAL);
  d.garch = create("Garch", kind === CLUSTERED ? { alpha: 0.1, beta: 0.8, hours: study.run.hours_per_step } : {});
  d.regimes = [];
  if (kind !== SWITCHING) return;
  d.observed = [];
  if (!study.regimes.length) {
    study.regimes = [["Usual", 10], ["Spell", 3]].map(([name, days]) => create("Regime", { name, days }));
    study.regime_hours = 0;
  }
  d.regimes = study.regimes.map(() => create("DriverRegime", { sigma: d.sigma, reversion_hours: d.reversion_hours }));
}
export function addRegime(study) {
  const daily = study.regime_hours > 0, n = study.regimes.length;
  study.regimes.push(create("Regime", { name: `Regime ${n + 1}`, days: 3, next: daily ? [...Array(n).fill(0.1), 1 - 0.1 * n] : study.regimes.some((r) => r.next.length) ? Array(n + 1).fill(1) : [] }));
  for (const r of study.regimes.slice(0, n)) if (r.next.length) r.next.push(daily ? 0.1 : 1);
  for (const d of study.drivers) if (d.regimes.length) d.regimes.push(create("DriverRegime", { sigma: d.regimes[0].sigma, reversion_hours: d.regimes[0].reversion_hours }));
}
export function removeRegime(study, i) {
  study.regimes.splice(i, 1);
  for (const r of study.regimes) if (r.next.length) r.next.splice(i, 1);
  for (const d of study.drivers) if (d.regimes.length) d.regimes.splice(i, 1);
  if (study.start_regime === i + 1) study.start_regime = 0; else if (study.start_regime > i + 1) study.start_regime -= 1;
  const gone = (c) => c.quantity === Quantity.REGIME && c.threshold === i + 1;
  for (const list of ["targets", "givens"]) {
    study[list] = study[list].filter((c) => !gone(c));
    for (const c of study[list]) if (c.quantity === Quantity.REGIME && c.threshold > i + 1) c.threshold -= 1, c.upper -= 1;
  }
}
/** Copy a fitted driver into the study. Its regimes become those of the study; returns the other drivers that had to give theirs up. */
export function applyFit(study, d, r) {
  for (const k of ["mean", "daily_swing", "peak_hour", "sigma", "reversion_hours", "distribution", "yearly_swing", "yearly_peak_day", "spread_swing", "spread_peak_day", "regimes", "garch"]) d[k] = r.driver[k];
  d.uncertain = 0;  // it was about the old average
  if (!r.regimes.length) return [];
  d.observed = [];
  const others = study.drivers.filter((o) => o !== d && o.regimes.length);
  for (const o of others) o.regimes = [];
  study.regimes = r.regimes;
  study.regime_hours = r.regime_hours;
  study.start_regime = 0;
  for (const list of ["targets", "givens"]) study[list] = study[list].filter((c) => c.quantity !== Quantity.REGIME);
  return others;
}

/** The shapes a driver can have, and the names of their numbers: location, scale, shape. */
export const FAMILIES = {
  [Family.NORMAL]: { label: "Normal" },
  [Family.LOGNORMAL]: { label: "Lognormal", fields: ["Lowest value", "Median above it", "Spread of the logarithm"], lower: true },
  [Family.WEIBULL]: { label: "Weibull (wind speed)", fields: ["Lowest value", "Scale", "Shape"], lower: true },
  [Family.GAMMA]: { label: "Gamma", fields: ["Lowest value", "Scale", "Shape"], lower: true },
  [Family.GUMBEL]: { label: "Gumbel (yearly maxima)", fields: ["Most likely value", "Scale"] },
  [Family.EXTREME_VALUE]: { label: "Extreme value", fields: ["Location", "Scale", "Tail (above 0 = heavy)"], signed: true },
  [Family.PARETO]: { label: "Pareto tail", fields: ["Lowest value", "Scale", "Tail (above 0 = heavy)"], lower: true, signed: true },
  [Family.STUDENT]: { label: "Student (heavy tails)", fields: ["Centre", "Scale", "Degrees of freedom"] },
  [Family.EMPIRICAL]: { label: "From data" },
};
/** Median of a driver without its daily cycle. */
export function typical(d) {
  const { family, location: l, scale: s, shape: k, quantiles: q } = d.distribution, half = Math.log(2);
  return d.mean + {
    [Family.NORMAL]: () => 0, [Family.LOGNORMAL]: () => l + s, [Family.WEIBULL]: () => l + s * half ** (1 / k), [Family.GAMMA]: () => l + s * k * Math.max(0, 1 - 1 / (9 * k)) ** 3,
    [Family.GUMBEL]: () => l - s * Math.log(half), [Family.EXTREME_VALUE]: () => k ? l + (s * (half ** -k - 1)) / k : l - s * Math.log(half),
    [Family.PARETO]: () => k ? l + (s * (2 ** k - 1)) / k : l + s * half, [Family.STUDENT]: () => l, [Family.EMPIRICAL]: () => q[q.length >> 1] ?? 0,
  }[family]();
}
/** Change the shape of a driver, starting from about the same centre and spread. */
export function assume(d, family) {
  const centre = typical(d), s = d.sigma || Math.abs(centre) / 4 || 1;
  const low = FAMILIES[family].lower && centre <= 0 ? centre - 2 * s : 0, m = centre - low;  // the lowest value is 0 where that can be
  const numbers = {
    [Family.LOGNORMAL]: { location: low, scale: m, shape: Math.min(s / m, 1.5) }, [Family.WEIBULL]: { location: low, scale: m / Math.log(2) ** 0.5, shape: 2 },
    [Family.GAMMA]: { location: low, scale: (s * s) / m, shape: (m / s) ** 2 }, [Family.GUMBEL]: { location: centre - 0.286 * s, scale: 0.78 * s },
    [Family.EXTREME_VALUE]: { location: centre - 0.286 * s, scale: 0.78 * s, shape: 0.05 }, [Family.PARETO]: { location: low, scale: m / Math.log(2), shape: 0 },
    [Family.STUDENT]: { location: centre, scale: 0.7 * s, shape: 4 },
  }[family];
  d.distribution = create("Distribution", { family, ...numbers });
  d.mean = family === Family.NORMAL ? centre : 0;
  d.sigma = s;
}
export const SIDES = { [Side.BELOW]: "below", [Side.ABOVE]: "above", [Side.BOTH]: "either side of" };

// --- geometry, in grid squares --------------------------------------------------------------------------

export const GENERATOR_RADIUS = 1.2, LOAD_SIZE = 1.1, TRANSFORMER_RADIUS = 0.75;

/** Place connections along each bus bar in the order of where they lead, so that few of them cross. */
export function layout(study) {
  const bars = new Map(study.buses.map((b) => [b.id, { id: b.id, x: b.x, y: b.y, half: 2, top: [], bottom: [] }]));
  const ends = [];
  const attach = (bar, x, y, otherY) => {
    const end = { x: bar.x, y: bar.y, toward: x, up: (otherY ?? y) < bar.y };
    (end.up ? bar.top : bar.bottom).push(end);
    ends.push(end);
    return end;
  };
  const branches = [], units = [];
  for (const b of study.branches) {
    const a = bars.get(b.from_bus), c = bars.get(b.to_bus);
    if (!a || !c) continue;
    const level = Math.abs(a.y - c.y) < 1;  // side by side: loop over the top
    branches.push({ b, level, from: attach(a, c.x, c.y, level ? a.y - 1 : c.y), to: attach(c, a.x, a.y, level ? c.y - 1 : a.y) });
  }
  for (const [kind, list] of [["generator", study.generators], ["load", study.loads]])
    for (const u of list) if (bars.has(u.bus)) units.push({ u, kind, end: attach(bars.get(u.bus), u.x, u.y) });
  for (const bar of bars.values()) {
    const most = Math.max(bar.top.length, bar.bottom.length);
    bar.half = Math.max(2, (most + 1) / 2);
    for (const side of [bar.top, bar.bottom]) {
      side.sort((p, q) => p.toward - q.toward);
      side.forEach((end, i) => { end.x = bar.x - bar.half + (2 * bar.half * (i + 1)) / (side.length + 1); });
    }
    // A single connection that can run straight does.
    for (const side of [bar.top, bar.bottom]) if (side.length === 1 && Math.abs(side[0].toward - bar.x) < bar.half) side[0].x = side[0].toward;
  }
  const route = (p, q, level, shift) => {
    if (level) { const y = Math.min(p.y, q.y) - 2 - shift; return [[p.x, p.y], [p.x, y], [q.x, y], [q.x, q.y]]; }
    if (Math.abs(p.x - q.x) < 0.05) return [[p.x, p.y], [q.x, q.y]];
    const y = (p.y + q.y) / 2 + shift;
    return [[p.x, p.y], [p.x, y], [q.x, y], [q.x, q.y]];
  };
  const parallel = new Map();
  const out = { buses: [...bars.values()], branches: [], units: [] };
  for (const { b, level, from, to } of branches) {
    const key = [b.from_bus, b.to_bus].sort((p, q) => p - q).join();
    const n = parallel.get(key) ?? 0;
    parallel.set(key, n + 1);
    const points = route(from, to, level, n * 0.8);
    out.branches.push({ id: b.id, kind: b.kind, points, ...middle(points) });
  }
  for (const { u, kind, end } of units) {
    const r = kind === "generator" ? GENERATOR_RADIUS : LOAD_SIZE, up = end.up;
    const stop = { x: u.x, y: up ? u.y + r : u.y - r };
    out.units.push({ id: u.id, kind, x: u.x, y: u.y, up, points: route(end, stop, false, 0) });
  }
  return out;
}

function middle(points) {
  const lengths = points.slice(1).map((p, i) => Math.hypot(p[0] - points[i][0], p[1] - points[i][1]));
  let longest = 0;
  lengths.forEach((l, i) => { if (l > lengths[longest]) longest = i; });
  const [a, b] = [points[longest], points[longest + 1]];
  return { x: (a[0] + b[0]) / 2, y: (a[1] + b[1]) / 2, across: Math.abs(a[1] - b[1]) < Math.abs(a[0] - b[0]) };
}

/** The element at a point, or null. `slack` is the pointer tolerance in grid squares. */
export function pick(shape, x, y, slack) {
  for (const u of shape.units) if (Math.hypot(u.x - x, u.y - y) < GENERATOR_RADIUS + slack * 0.5) return `${u.kind}:${u.id}`;
  for (const b of shape.buses) if (Math.abs(b.y - y) < 0.3 + slack && Math.abs(b.x - x) < b.half + slack) return `bus:${b.id}`;
  let best = null, least = 0.15 + slack;
  for (const b of shape.branches) {
    if (b.kind === BranchKind.TRANSFORMER && Math.hypot(b.x - x, b.y - y) < 1.4) return `branch:${b.id}`;
    for (let i = 1; i < b.points.length; i++) {
      const [ax, ay] = b.points[i - 1], dx = b.points[i][0] - ax, dy = b.points[i][1] - ay;
      const t = Math.max(0, Math.min(1, ((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy || 1)));
      const d = Math.hypot(x - ax - t * dx, y - ay - t * dy);
      if (d < least) least = d, best = `branch:${b.id}`;
    }
  }
  return best;
}
