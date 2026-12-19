// Tools, pointer and keyboard handling, files and runs.
import { BranchKind } from "./schema.js";
import { Doc, KINDS, emptyStudy, layout, pick } from "./model.js";
import { Panels, h } from "./panels.js";
import { View } from "./view.js";
import { decode, encode } from "./wire.js";

const $ = (id) => document.getElementById(id);
const DRAFT = "pg-draft", PROTOBUF = "application/x-protobuf";
const canvas = $("sheet"), box = $("marquee");
const doc = new Doc(emptyStudy());
let tool = "select", shape = layout(doc.study), wire = null, hover = null, running = null, savedAs = null, savedText = doc.saved;

// --- messages -----------------------------------------------------------------------------------
let quiet;
function say(message) {
  $("message").textContent = message;
  $("message").hidden = !message;
  clearTimeout(quiet);
  quiet = setTimeout(() => { $("message").hidden = true; }, 7000);
}
const attempt = (f) => async (...a) => { try { await f(...a); } catch (e) { say(e.message); } };

// --- drawing --------------------------------------------------------------------------------------
const actions = {
  say, api, result: null, ranStudy: null, stale: false, mode: "loading",
  focus(key) {
    doc.select([key]);
    const [kind, id] = key.split(":"), at = kind === "branch" ? shape.branches.find((b) => b.id === +id) : doc.get(key);
    if (!at) return;
    const [x, y] = [at.x, at.y], c = view.camera;
    if (Math.abs(x - c.x) * c.zoom > canvas.clientWidth * 0.45 || Math.abs(y - c.y) * c.zoom > canvas.clientHeight * 0.45) Object.assign(c, { x, y });
    c.zoom = Math.max(c.zoom, 9);
    view.draw();
    panels.show("element");
  },
  paintBy(mode) { actions.mode = mode; redraw(); },
};
const panels = new Panels(doc, $("panel"), actions);
let view;
try {
  view = new View(canvas);
} catch (e) {
  $("fallback").hidden = false;
  $("fallback").textContent = `${e.message} The diagram cannot be drawn, but the forms still work.`;
  view = { camera: { x: 0, y: 0, zoom: 1 }, build() {}, draw() {}, fit() {}, toWorld: () => [0, 0], zoomAt() {} };
}

function painter() {
  if (!actions.result || !actions.mode) return null;
  const field = { loading: "mean_peak_loading", overload: "overload_probability", out: "out_probability" }[actions.mode];
  const values = new Map(actions.result.branches.map((b) => [b.id, b[field]]));
  return (id) => values.has(id) ? { value: values.get(id), label: `${(values.get(id) * 100).toPrecision(values.get(id) < 0.1 ? 2 : 3)}%` } : null;
}
function redraw() {
  shape = layout(doc.study);
  view.build(doc.study, shape, doc.selection, painter(), (v, colors) => {
    const bar = hover && shape.buses.find((b) => `bus:${b.id}` === hover);
    if (bar) v.segment([bar.x - bar.half, bar.y], [bar.x + bar.half, bar.y], 1.1, 12, colors.halo);
    const from = wire && shape.buses.find((b) => b.id === wire.from);
    if (from) v.segment([from.x, from.y], wire.to, 0.12, 2, colors.accent);
    if (tool === "bus" && wire?.ghost) v.segment([wire.ghost[0] - 2, wire.ghost[1]], [wire.ghost[0] + 2, wire.ghost[1]], 0.36, 3, colors.halo);
  });
  $("legend").hidden = !painter();
}
view.rebuild = redraw;

doc.addEventListener("change", ({ detail }) => {
  if (actions.result) actions.stale = JSON.stringify(doc.study) !== actions.ranText;
  if (detail.structural || panels.tab === "results") panels.show();
  $("undo").disabled = !doc.past.length;
  $("redo").disabled = !doc.future.length;
  $("name").value = doc.study.name;
  document.title = `${doc.study.name || "Untitled study"} – Grid editor`;
  redraw();
  clearTimeout(doc.draft);
  doc.draft = setTimeout(keepDraft, 400);
});
doc.addEventListener("select", () => { if (doc.selection.size || panels.tab === "element") panels.show(doc.selection.size ? "element" : panels.tab); redraw(); });

function keepDraft() {
  try { localStorage.setItem(DRAFT, JSON.stringify({ study: btoa(Array.from(encode("Study", doc.study), (b) => String.fromCharCode(b)).join("")), savedAs, clean: doc.saved === savedText })); } catch { /* private window, or full */ }
}
addEventListener("pagehide", keepDraft);

// --- tools ------------------------------------------------------------------------------------------
const HINTS = {
  select: "Click to select. Drag to move, or drag across the sheet to select several.", pan: "Drag to move the sheet. Scroll to zoom.", bus: "Click to place a bus.",
  line: "Click the first bus.", transformer: "Click the first bus.", generator: "Click a bus to connect a generator.", load: "Click a bus to connect a load.",
};
function use(next) {
  tool = next;
  wire = null;
  for (const b of document.querySelectorAll("[data-tool]")) b.setAttribute("aria-pressed", b.dataset.tool === tool);
  canvas.dataset.tool = tool;
  $("hint").textContent = HINTS[tool];
  redraw();
}
for (const b of document.querySelectorAll("[data-tool]")) b.addEventListener("click", () => use(b.dataset.tool));

const snap = (v) => Math.round(v);
const at = (e) => view.toWorld(e.clientX, e.clientY);
const slack = (e) => (e.pointerType === "touch" ? 16 : 6) / view.camera.zoom;
const busAt = (e) => { const key = pick(shape, ...at(e), slack(e) * 1.5); return key?.startsWith("bus:") ? +key.slice(4) : null; };

/** A free place next to a bus for a new generator (above) or load (below). */
function freeSpot(bus, dy) {
  const b = doc.find("bus", bus), taken = [...doc.study.generators, ...doc.study.loads];
  for (let i = 0; ; i++) {
    const x = b.x + Math.ceil(i / 2) * 6 * (i % 2 ? 1 : -1), y = b.y + dy;
    if (!taken.some((t) => Math.hypot(t.x - x, t.y - y) < 4)) return [x, y];
  }
}

const pointers = new Map();
let drag = null;
canvas.addEventListener("pointerdown", (e) => {
  canvas.setPointerCapture(e.pointerId);
  pointers.set(e.pointerId, [e.clientX, e.clientY]);
  if (pointers.size > 1) { drag = { kind: "pinch" }; return; }
  const [x, y] = at(e);
  if (e.button === 1 || e.button === 2 || tool === "pan" || spaceDown) { drag = { kind: "pan" }; return; }
  if (e.button) return;
  if (tool === "bus") { const b = doc.addBus(snap(x), snap(y)); doc.commit(); doc.select([`bus:${b.id}`]); return; }
  if (tool === "generator" || tool === "load") {
    const bus = busAt(e);
    if (bus === null) return say(`Click a bus to connect the ${tool}.`);
    const u = tool === "generator" ? doc.addGenerator(bus, ...freeSpot(bus, -5)) : doc.addLoad(bus, ...freeSpot(bus, 5));
    doc.commit();
    return doc.select([`${tool}:${u.id}`]);
  }
  if (tool === "line" || tool === "transformer") {
    const bus = busAt(e);
    if (bus === null) { if (!wire) say("Start on a bus."); wire = null; $("hint").textContent = HINTS[tool]; return redraw(); }
    if (!wire) { wire = { from: bus, to: [x, y] }; $("hint").textContent = "Click the second bus. Press Esc to cancel."; return redraw(); }
    if (wire.from === bus) return;
    const b = doc.addBranch(wire.from, bus, tool === "line" ? BranchKind.LINE : BranchKind.TRANSFORMER);
    wire = null;
    $("hint").textContent = HINTS[tool];
    doc.commit();
    return doc.select([`branch:${b.id}`]);
  }
  const key = pick(shape, x, y, slack(e));
  if (!key) {
    drag = e.pointerType === "touch" ? { kind: "pan", tap: true } : { kind: "marquee", x: e.clientX, y: e.clientY, keep: e.shiftKey ? [...doc.selection] : [] };
    return;
  }
  if (e.shiftKey) { const s = new Set(doc.selection); if (!s.delete(key)) s.add(key); return doc.select(s); }
  if (!doc.selection.has(key)) doc.select([key]);
  // A moved bus takes its generators and loads along.
  const moving = new Set(doc.selection);
  for (const u of [...doc.study.generators.map((g) => ["generator", g]), ...doc.study.loads.map((l) => ["load", l])]) if (moving.has(`bus:${u[1].bus}`)) moving.add(`${u[0]}:${u[1].id}`);
  drag = { kind: "move", x, y, items: [...moving].map((k) => doc.get(k)).filter((i) => "x" in i).map((i) => [i, i.x, i.y]) };
});
canvas.addEventListener("pointermove", (e) => {
  const last = pointers.get(e.pointerId), [x, y] = at(e);
  if (!last) {
    const over = tool === "pan" || tool === "bus" ? null : pick(shape, x, y, slack(e));
    const bus = over?.startsWith("bus:") && tool !== "select" ? over : null;
    canvas.classList.toggle("over", !!over);
    if (wire?.from) wire.to = [x, y];
    if (tool === "bus") wire = { ghost: [snap(x), snap(y)] };
    if (bus !== hover || wire) { hover = bus; redraw(); }
    return;
  }
  if (drag?.kind === "pinch") {
    const before = [...pointers.values()];
    pointers.set(e.pointerId, [e.clientX, e.clientY]);
    const now = [...pointers.values()], mid = (p) => [(p[0][0] + p[1][0]) / 2, (p[0][1] + p[1][1]) / 2], gap = (p) => Math.hypot(p[0][0] - p[1][0], p[0][1] - p[1][1]) || 1;
    const [a, b] = [mid(before), mid(now)];
    view.camera.x -= (b[0] - a[0]) / view.camera.zoom;
    view.camera.y -= (b[1] - a[1]) / view.camera.zoom;
    return view.zoomAt(...b, gap(now) / gap(before));
  }
  pointers.set(e.pointerId, [e.clientX, e.clientY]);
  if (drag?.kind === "pan") {
    view.camera.x -= (e.clientX - last[0]) / view.camera.zoom;
    view.camera.y -= (e.clientY - last[1]) / view.camera.zoom;
    view.draw();
  } else if (drag?.kind === "move") {
    const dx = snap(x - drag.x), dy = snap(y - drag.y);
    if (dx === drag.dx && dy === drag.dy) return;
    Object.assign(drag, { dx, dy });
    for (const [item, ox, oy] of drag.items) item.x = ox + dx, item.y = oy + dy;
    redraw();
  } else if (drag?.kind === "marquee") {
    const r = canvas.getBoundingClientRect();
    Object.assign(box.style, { left: `${Math.min(e.clientX, drag.x) - r.left}px`, top: `${Math.min(e.clientY, drag.y) - r.top}px`, width: `${Math.abs(e.clientX - drag.x)}px`, height: `${Math.abs(e.clientY - drag.y)}px` });
    box.hidden = false;
  }
});
function release(e) {
  if (!pointers.delete(e.pointerId)) return;
  if (pointers.size) return;
  const d = drag;
  drag = null;
  if (d?.kind === "move") doc.commit(false);
  if (d?.kind === "marquee") {
    box.hidden = true;
    const [x0, y0] = view.toWorld(Math.min(d.x, e.clientX), Math.min(d.y, e.clientY)), [x1, y1] = view.toWorld(Math.max(d.x, e.clientX), Math.max(d.y, e.clientY));
    const inside = (p) => p.x >= x0 && p.x <= x1 && p.y >= y0 && p.y <= y1;
    const small = Math.abs(e.clientX - d.x) + Math.abs(e.clientY - d.y) < 5;
    doc.select([...d.keep, ...(small ? [] : [...shape.buses.filter(inside).map((b) => `bus:${b.id}`), ...shape.units.filter(inside).map((u) => `${u.kind}:${u.id}`), ...shape.branches.filter(inside).map((b) => `branch:${b.id}`)])]);
  }
}
canvas.addEventListener("pointerup", release);
canvas.addEventListener("pointercancel", release);
canvas.addEventListener("pointerleave", () => { if (hover || wire?.ghost) { hover = null; if (wire?.ghost) wire = null; redraw(); } });
canvas.addEventListener("contextmenu", (e) => e.preventDefault());
canvas.addEventListener("wheel", (e) => { e.preventDefault(); view.zoomAt(e.clientX, e.clientY, Math.exp(-e.deltaY * (e.deltaMode ? 0.05 : 0.0015))); }, { passive: false });

let spaceDown = false;
const KEYS = { v: "select", h: "pan", b: "bus", l: "line", t: "transformer", g: "generator", d: "load" };
addEventListener("keydown", (e) => {
  const key = e.key.toLowerCase(), typing = e.target.matches("input, textarea, select");
  if (document.querySelector("dialog[open]")) return;
  if (e.ctrlKey || e.metaKey) {
    if (key === "s") { e.preventDefault(); e.target.blur(); save(); }
    else if (key === "enter") { e.preventDefault(); e.target.blur(); run(); }
    else if (typing) return;
    else if (key === "z") { e.preventDefault(); e.shiftKey ? doc.redo() : doc.undo(); }
    else if (key === "y") { e.preventDefault(); doc.redo(); }
    else if (key === "a") { e.preventDefault(); doc.select(["bus", "branch", "generator", "load"].flatMap((k) => doc.study[KINDS[k]].map((i) => `${k}:${i.id}`))); }
    return;
  }
  if (typing || e.altKey) return;
  if (key === " " && e.target === canvas) { e.preventDefault(); spaceDown = true; }
  else if (key === "escape") { if (wire) { wire = null; $("hint").textContent = HINTS[tool]; redraw(); } else if (tool !== "select") use("select"); else doc.select([]); }
  else if ((key === "delete" || key === "backspace") && doc.selection.size) { e.preventDefault(); doc.remove([...doc.selection]); panels.show(); }
  else if (key === "f") view.fit(shape);
  else if (key === "+" || key === "=" || key === "-") zoom(key === "-" ? 0.8 : 1.25);
  else if (KEYS[key]) use(KEYS[key]);
  else if (key.startsWith("arrow") && e.target === canvas) {
    e.preventDefault();
    const [dx, dy] = { arrowleft: [-1, 0], arrowright: [1, 0], arrowup: [0, -1], arrowdown: [0, 1] }[key], items = [...doc.selection].map((k) => doc.get(k)).filter((i) => "x" in i);
    if (items.length) { for (const i of items) i.x += dx, i.y += dy; doc.commit(false); } else { view.camera.x += dx * 2; view.camera.y += dy * 2; view.draw(); }
  }
});
addEventListener("keyup", (e) => { if (e.key === " ") spaceDown = false; });
function zoom(factor) { const r = canvas.getBoundingClientRect(); view.zoomAt(r.left + r.width / 2, r.top + r.height / 2, factor); }

// --- files ----------------------------------------------------------------------------------------------
async function api(method, path, body, signal) {
  const r = await fetch(path, { method, body, signal, headers: body ? { "Content-Type": PROTOBUF } : {} }).catch((e) => { throw e instanceof TypeError ? new Error("The server cannot be reached.") : e; });
  if (!r.ok) throw new Error(await r.text() || `The server answered ${r.status}`);
  return new Uint8Array(await r.arrayBuffer());
}
function open(study, name, clean = true) {
  running?.abort();
  Object.assign(actions, { result: null, ranStudy: null, stale: false });
  savedAs = name;
  doc.load(study);
  savedText = clean ? doc.saved : null;
  use("select");
  panels.show(panels.tab === "results" ? "element" : panels.tab);
  view.fit(shape);
}
const unsaved = () => doc.saved !== savedText && doc.study.buses.length > 0;
/** Ask before something that cannot be undone. */
function confirmed(question, yes) {
  return new Promise((resolve) => {
    const d = $("confirm");
    $("confirm-text").textContent = question;
    $("confirm-yes").textContent = yes;
    d.returnValue = "";
    d.addEventListener("close", () => resolve(d.returnValue === "yes"), { once: true });
    d.showModal();
  });
}
const mayReplace = async () => !unsaved() || confirmed("Replace the current study? Its unsaved changes will be lost.", "Replace");

const save = attempt(async () => {
  const name = doc.study.name.trim();
  if (!name) { $("name").focus(); return say("Give the study a name first."); }
  if (name !== savedAs) {
    const { studies } = decode("StudyList", await api("GET", "/api/studies"));
    if (studies.some((s) => s.name.toLowerCase() === name.toLowerCase()) && !(await confirmed(`Replace the saved study “${name}”?`, "Replace"))) return;
  }
  const text = doc.saved;
  await api("PUT", `/api/studies/${encodeURIComponent(name)}`, encode("Study", doc.study));
  savedAs = name;
  savedText = text;
  say(`Saved “${name}”.`);
});
const browse = attempt(async () => {
  const list = $("saved"), { studies } = decode("StudyList", await api("GET", "/api/studies"));
  const load = (path, name) => attempt(async () => {
    $("open").close();
    if (await mayReplace()) open(decode("Study", await api("GET", path)), name);
  });
  list.replaceChildren(...studies.sort((a, b) => b.modified - a.modified).map((s) => h("li", {}, h("button", { type: "button", onclick: load(`/api/studies/${encodeURIComponent(s.name)}`, s.name) }, h("b", {}, s.name), h("span", {}, new Date(s.modified * 1000).toLocaleString())),
    h("button", { type: "button", class: "quiet", "aria-label": `Delete ${s.name}`, onclick: attempt(async () => { $("open").close(); if (await confirmed(`Delete the saved study “${s.name}”? This cannot be undone.`, "Delete")) { await api("DELETE", `/api/studies/${encodeURIComponent(s.name)}`); if (savedAs === s.name) savedAs = savedText = null; } browse(); }) }, "Delete"))));
  $("none").hidden = studies.length > 0;
  $("example").onclick = load("/examples/nine-bus.pgstudy", null);
  $("kentucky").onclick = load("/examples/kentucky.pgstudy", null);
  if (!$("open").open) $("open").showModal();
});
$("new").addEventListener("click", attempt(async () => { if (await mayReplace()) open(emptyStudy(), null); }));
$("save").addEventListener("click", save);
$("browse").addEventListener("click", browse);
$("download").addEventListener("click", attempt(() => {
  const url = URL.createObjectURL(new Blob([encode("Study", doc.study)], { type: PROTOBUF }));
  h("a", { href: url, download: `${doc.study.name.replace(/[^\p{L}\p{N} ._()-]/gu, "_") || "study"}.pgstudy` }).click();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
}));
$("file").addEventListener("change", attempt(async (e) => {
  const [file] = e.target.files;
  e.target.value = "";
  $("open").close();
  if (!file) return;
  const study = decode("Study", new Uint8Array(await file.arrayBuffer()));
  if (await mayReplace()) open(study, null, false);
}));
$("name").addEventListener("change", (e) => { doc.study.name = e.target.value.trim(); doc.commit(false); });
$("undo").addEventListener("click", () => doc.undo());
$("redo").addEventListener("click", () => doc.redo());
$("fit").addEventListener("click", () => view.fit(shape));
$("zoom-in").addEventListener("click", () => zoom(1.25));
$("zoom-out").addEventListener("click", () => zoom(0.8));
const tabs = [...document.querySelectorAll("[role=tab]")];
tabs.forEach((b, i) => {
  b.addEventListener("click", () => panels.show(b.id.slice(4)));
  b.addEventListener("keydown", (e) => { const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key]; if (step) { const next = tabs[(i + step + tabs.length) % tabs.length]; next.focus(); next.click(); } });
});

// --- runs -------------------------------------------------------------------------------------------------
const run = attempt(async () => {
  if (running) return running.abort();
  const abort = running = new AbortController(), study = structuredClone(doc.study), start = performance.now();
  const clock = setInterval(() => { $("run").textContent = `Stop (${Math.round((performance.now() - start) / 1000)} s)`; }, 250);
  $("run").textContent = "Stop";
  try {
    const result = decode("Result", await api("POST", "/api/run", encode("Study", study), abort.signal));
    if (running !== abort) return;
    Object.assign(actions, { result, ranStudy: study, ranText: JSON.stringify(study), stale: JSON.stringify(study) !== JSON.stringify(doc.study) });
    panels.show("results");
    redraw();
  } catch (e) {
    if (e.name !== "AbortError") throw e;
  } finally {
    clearInterval(clock);
    if (running === abort) running = null;
    $("run").textContent = "Run";
  }
});
$("run").addEventListener("click", run);

// --- start -------------------------------------------------------------------------------------------------
(async () => {
  let draft = null;
  try { draft = JSON.parse(localStorage.getItem(DRAFT)); } catch { /* damaged: start fresh */ }
  try {
    if (draft) return open(decode("Study", Uint8Array.from(atob(draft.study), (c) => c.charCodeAt(0))), draft.savedAs, draft.clean);
  } catch { /* damaged: start fresh */ }
  try { open(decode("Study", await api("GET", "/examples/nine-bus.pgstudy")), null); } catch { open(emptyStudy(), null); }
})();
