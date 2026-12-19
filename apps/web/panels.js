// The forms and results beside the diagram. User text always goes in through textContent or value.
import { BranchKind, Comparison, Family, Model, Quantity, Side, Summary, WearProcess, When } from "./schema.js";
import { CLUSTERED, FAMILIES, KINDS, MAX_REGIMES, PLAIN, QUANTITIES, SIDES, SWITCHING, WHEN, addRegime, applyFit, assume, describe, move, movement, removeRegime, usesVoltage } from "./model.js";
import { chart } from "./charts.js";
import { fitDialog } from "./fit.js";
import { create } from "./wire.js";

/** h("div", {class: "x", onclick: f}, child, "text") */
export function h(tag, props = {}, ...children) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) {
    if (v === undefined || v === false) continue;
    if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k in e && typeof v !== "string") e[k] = v;
    else if (k === "value") e.value = v;
    else e.setAttribute(k, v === true ? "" : v);
  }
  e.append(...children.flat(Infinity).filter((c) => c !== null && c !== undefined && c !== false));
  return e;
}

export function probability(p) {
  if (p === 0 || p === 1) return `${p * 100}%`;
  if (p >= 0.001) return `${(p * 100).toPrecision(p > 0.9995 ? 5 : 3)}%`;
  const power = Math.floor(Math.log10(p));
  return `${(p / 10 ** power).toFixed(1)} × 10${[...String(power)].map((c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c] ?? "⁻").join("")}`;
}
export const percent = (v) => `${(v * 100).toFixed(v < 0.1 && v > 0 ? 1 : 0)}%`;
export const number = (v, digits = 4) => Math.abs(v) >= 1e5 ? Math.round(v).toLocaleString() : String(+v.toPrecision(digits));
const START = { [Quantity.BUS_VOLTAGE]: 0.9, [Quantity.BRANCH_TEMPERATURE]: 100 };  // of a threshold; otherwise 1
const hour = (run, i) => +(run.start_hour + i * run.hours_per_step).toFixed(2);

export class Panels {
  constructor(doc, root, actions) {
    Object.assign(this, { doc, root, actions, tab: "element", uid: 0 });
  }
  show(tab = this.tab) {
    this.tab = tab;
    const content = { element: () => this.element(), drivers: () => this.drivers(), question: () => this.question(), results: () => this.results() }[tab]();
    const scroll = this.root.scrollTop, same = this.root.dataset.tab === tab;
    this.root.dataset.tab = tab;
    this.root.setAttribute("aria-labelledby", `tab-${tab}`);
    this.root.replaceChildren(...[content].flat().filter(Boolean));
    this.root.scrollTop = same ? scroll : 0;
    for (const b of document.querySelectorAll("[role=tab]")) b.setAttribute("aria-selected", b.id === `tab-${tab}`), b.tabIndex = b.id === `tab-${tab}` ? 0 : -1;
  }

  // --- fields ------------------------------------------------------------------------------------
  row(label, control, unit, note) {
    control.id = `f${++this.uid}`;
    return h("div", { class: "field" }, h("label", { for: control.id }, label), h("span", { class: "control" }, control, unit ? h("span", { class: "unit" }, unit) : null), note ? h("small", {}, note) : null);
  }
  text(o, key, label) {
    return this.row(label, h("input", { type: "text", value: o[key], maxlength: "80", onchange: (e) => { o[key] = e.target.value.trim(); this.doc.commit(false); } }));
  }
  number(o, key, label, { unit, scale = 1, min, max, whole, note } = {}) {
    const shown = () => String(+(o[key] * scale).toPrecision(10));
    return this.row(label, h("input", {
      type: "number", step: whole ? "1" : "any", value: shown(), min: min?.toString(), max: max?.toString(),
      onchange: (e) => {
        const v = e.target.valueAsNumber, ok = Number.isFinite(v) && (min === undefined || v >= min) && (max === undefined || v <= max) && (!whole || Number.isInteger(v));
        e.target.setAttribute("aria-invalid", !ok);
        if (ok) { o[key] = v / scale; this.doc.commit(false); } else this.actions.say(`${label} must be ${whole ? "a whole number" : "a number"}${min !== undefined ? ` of at least ${min}` : ""}${max !== undefined ? ` and at most ${max}` : ""}.`);
      },
    }), unit, note);
  }
  select(o, key, label, options, structural = false) {
    const control = h("select", { onchange: (e) => { o[key] = +e.target.value; this.doc.commit(structural); } }, options.map(([v, t]) => h("option", { value: String(v) }, t)));
    control.value = String(o[key]);
    return label === null ? (control.setAttribute("aria-label", "Choice"), control) : this.row(label, control);
  }
  checkbox(o, key, label) {
    const id = `f${++this.uid}`;
    return h("div", { class: "check" }, h("input", { id, type: "checkbox", checked: o[key], onchange: (e) => { o[key] = e.target.checked; this.doc.commit(); } }), h("label", { for: id }, label));
  }
  section(title, ...children) { return h("section", {}, h("h3", {}, title), ...children.flat(3)); }
  drop(list, item, what) {
    return h("button", { class: "quiet", type: "button", "aria-label": `Remove ${what}`, title: "Remove", onclick: () => { list.splice(list.indexOf(item), 1); this.doc.commit(); } }, "Remove");
  }
  names(kind) { return this.doc.study[KINDS[kind]].map((e) => [e.id, e.name || `${kind} ${e.id}`]); }
  /** Effects of drivers on one quantity. `scale` turns stored fractions into percent. */
  effects(list, title, { scale = 1, word, start }) {
    const drivers = this.names("driver");
    const unitOf = (id) => this.doc.find("driver", id)?.unit || "unit";
    return this.section(title,
      list.map((e) => h("fieldset", {}, h("legend", {}, `Effect of ${this.doc.find("driver", e.driver)?.name ?? "a driver"}`),
        this.select(e, "driver", "Driver", drivers, true),
        this.number(e, "coefficient", `${word} per ${unitOf(e.driver)}`, { scale, unit: scale === 100 ? "%" : "" }),
        this.select(e, "side", "Counted when the driver is", Object.entries(SIDES)),
        this.number(e, "reference", "This value", { unit: unitOf(e.driver) }), this.doubt(e, scale), this.drop(list, e, "effect"))),
      drivers.length ? h("button", { type: "button", onclick: () => { list.push(create("Effect", { driver: drivers[0][0], ...start })); this.doc.commit(); } }, "Add a weather effect")
        : h("p", { class: "hint" }, "Add a driver on the Weather tab to link it here."));
  }
  /** What is said about an uncertain number that comes with the study: its draws cannot be edited here, only left out. */
  doubt(o, scale = 1) {
    const u = o.uncertain && this.doc.study.uncertain.find((x) => x.id === o.uncertain);
    if (!u) return null;
    const mean = u.draws.reduce((a, b) => a + b, 0) / u.draws.length, sd = Math.sqrt(u.draws.reduce((a, b) => a + (b - mean) ** 2, 0) / u.draws.length);
    return h("p", { class: "hint" }, `Uncertain by ± ${number(sd * scale, 2)} (${u.draws.length} draws from data). `, h("button", { type: "button", class: "link", onclick: () => { o.uncertain = 0; this.doc.commit(); } }, "Treat as exact"));
  }
  reliability(r) {
    return [
      this.section("Failure and repair",
        this.number(r, "failures_per_year", "Failures per year", { min: 0, note: "In normal conditions, before the effects below" }), this.doubt(r),
        this.number(r, "repair_hours", "Mean repair time", { unit: "h", min: 0, note: "0 means no repair during the study" }), this.checkbox(r, "starts_out", "Out of service at the start")),
      this.effects(r.effects, "Weather effect on failures", { word: "Log failure rate", start: { coefficient: 0.1, side: Side.BELOW } }),
      h("details", { open: r.wear_effect !== 0 || r.wear_limit !== 0 }, h("summary", {}, "Wear over time"),
        h("button", { type: "button", onclick: () => fitDialog(Model.WEAR_MODEL, r, "Fit wear to readings", this.actions.api, () => this.doc.commit()) }, "Fit to a data file"),
        this.number(r, "initial_wear", "Wear at the start"), this.number(r, "wear_per_day", "Average wear per day"),
        this.number(r, "wear_per_day_error", "Uncertainty of that average", { min: 0, note: "Standard error; each scenario draws its own rate" }),
        this.number(r, "wear_sigma", "Random variation after one day", { min: 0 }),
        this.select(r, "wear_process", "Wear can", [[WearProcess.WIENER, "rise and fall"], [WearProcess.GAMMA_PROCESS, "only rise"]]),
        this.number(r, "wear_limit", "Worn out at", { min: 0, note: "Fails on reaching this; a repair sets the wear to 0. 0 means no limit." }), this.number(r, "wear_effect", "Log failure rate per unit of wear")),
    ];
  }

  // --- tabs ----------------------------------------------------------------------------------------
  element() {
    const { doc } = this, keys = [...doc.selection];
    if (keys.length > 1) return [h("h2", {}, `${keys.length} elements selected`), h("p", { class: "hint" }, "Drag any of them to move them all."), h("button", { type: "button", class: "danger", onclick: () => doc.remove(keys) }, "Delete them")];
    if (!keys.length) return this.contents();
    const kind = keys[0].split(":")[0], e = doc.get(keys[0]);
    const ac = doc.study.run.ac;  // fields that only matter for voltages stay hidden without them
    const bus = (key, label) => this.select(e, key, label, this.names("bus"), true);
    const body = {
      bus: () => [this.section("Bus", this.number(e, "base_kv", "Nominal voltage", { unit: "kV", min: 0 }), ac ? this.number(e, "shunt_mvar", "Capacitor", { unit: "Mvar", note: "Negative for a reactor" }) : null)],
      generator: () => [this.section("Generator", bus("bus", "Connected to"), this.number(e, "capacity_mw", "Capacity", { unit: "MW", min: 0 }),
        this.number(e, "cost_per_mwh", "Running cost", { unit: "$/MWh", note: "Cheaper units run first; equal costs share the load" }),
        ac ? [this.checkbox(e, "no_voltage_control", "Does not control voltage"), e.no_voltage_control ? null : [this.number(e, "voltage_pu", "Voltage it holds", { unit: "pu", min: 0, max: 1.5, note: "0 means 1 pu" }),
          this.number(e, "min_mvar", "Lowest reactive power", { unit: "Mvar" }), this.number(e, "max_mvar", "Highest reactive power", { unit: "Mvar", note: "Both 0 means no limits" })]] : null), ...this.reliability(e.reliability),
        this.effects(e.capacity_effects, "Weather effect on capacity", { scale: 100, word: "Capacity change", start: { coefficient: -0.01, side: Side.ABOVE } })],
      load: () => [this.section("Load", bus("bus", "Connected to"), this.number(e, "demand_mw", "Average demand", { unit: "MW", min: 0 }), ac ? this.number(e, "demand_mvar", "Reactive demand", { unit: "Mvar" }) : null,
        this.number(e, "daily_swing", "Rise at the daily peak", { scale: 100, unit: "%", min: 0, max: 100 }), this.number(e, "peak_hour", "Hour of the peak", { min: 0, max: 24 })),
      this.effects(e.demand_effects, "Weather effect on demand", { scale: 100, word: "Demand change", start: { coefficient: 0.01, side: Side.BELOW } })],
      branch: () => [this.section(e.kind === BranchKind.TRANSFORMER ? "Transformer" : "Line",
        this.select(e, "kind", "Type", [[BranchKind.LINE, "Line"], [BranchKind.TRANSFORMER, "Transformer"]], true), bus("from_bus", "From"), bus("to_bus", "To"),
        this.number(e, "reactance_pu", "Reactance", { unit: "pu", note: "On a 100 MVA base" }),
        ac ? [this.number(e, "resistance_pu", "Resistance", { unit: "pu" }), this.number(e, "charging_pu", "Line charging", { unit: "pu" }), this.number(e, "tap_ratio", "Tap ratio", { min: 0, max: 10, note: "At the From end; 0 means 1" })] : null,
        this.number(e, "rating_mw", "Rating", { unit: ac ? "MVA" : "MW", min: 0, note: "0 means unrated" }),
        this.number(e, "trip_loading", "Protection trips at", { scale: 100, unit: "%", min: 0, note: "Percent of rating; 0 means never" })),
      this.section("Temperature", this.select(e.thermal, "ambient_driver", "Surroundings follow", [[0, "a fixed value"], ...this.names("driver")], true),
        e.thermal.ambient_driver ? null : this.number(e.thermal, "ambient_c", "Surrounding temperature", { unit: "°C" }), this.number(e.thermal, "rise_c", "Rise at full rating", { unit: "°C", min: 0, note: "0 turns the temperature model off" }),
        this.number(e.thermal, "tau_hours", "Time constant", { unit: "h", min: 0 }), this.number(e.thermal, "exponent", "Loading exponent", { min: 0.1, max: 4 })),
      ...this.reliability(e.reliability), this.effects(e.rating_effects, "Weather effect on rating", { scale: 100, word: "Rating change", start: { coefficient: 0.01, side: Side.BELOW } })],
    }[kind]();
    return [this.text(e, "name", "Name"), ...body, h("button", { type: "button", class: "danger", onclick: () => doc.remove(keys) }, "Delete")];
  }
  contents() {
    const s = this.doc.study;
    if (!s.buses.length) return [h("h2", {}, "Start your network"), h("ol", { class: "steps" }, h("li", {}, "Choose Bus, then click the sheet to place two or more."), h("li", {}, "Choose Line, then click one bus and then another."), h("li", {}, "Add a generator and a load by clicking a bus."), h("li", {}, "Set the weather and the question, then run."))];
    return [h("h2", {}, "Network"), h("p", { class: "hint" }, "Select something on the sheet, or here, to edit it."),
      ["bus", "branch", "generator", "load"].map((kind) => s[KINDS[kind]].length ? h("details", { open: s[KINDS[kind]].length <= 12 }, h("summary", {}, `${{ bus: "Buses", branch: "Lines and transformers", generator: "Generators", load: "Loads" }[kind]} (${s[KINDS[kind]].length})`),
        h("div", { class: "chips" }, s[KINDS[kind]].slice(0, 400).map((e) => h("button", { type: "button", onclick: () => this.actions.focus(`${kind}:${e.id}`) }, e.name || `${kind} ${e.id}`)))) : null)].flat();
  }
  drivers() {
    const { doc } = this, s = doc.study, names = this.names("driver");
    return [h("h2", {}, "Weather and other outside drivers"),
      h("p", { class: "hint" }, "Each follows daily and yearly cycles plus a random deviation that fades over time. Elements react to them through their effects."),
      s.drivers.map((d) => h("details", { class: "card", open: s.drivers.length < 4 }, h("summary", {}, d.name || "Driver"), this.text(d, "name", "Name"), this.text(d, "unit", "Unit"),
        h("button", { type: "button", onclick: () => fitDialog(Model.DRIVER_MODEL, d, `Fit “${d.name}” to data`, this.actions.api, (r) => { const others = applyFit(s, d, r); doc.commit(); if (others.length) this.actions.say(`The study now has the regimes of this fit, so ${others.map((o) => o.name).join(", ")} no longer follow${others.length > 1 ? "" : "s"} any.`); }) }, "Fit to a data file"),
        this.row("Deviation moves as", this.moves(d)), this.shape(d), this.number(d, "daily_swing", "Rise at the daily peak", { unit: d.unit }), this.number(d, "peak_hour", "Hour of the peak", { min: 0, max: 24 }),
        movement(d) === SWITCHING ? null : this.number(d, "reversion_hours", "Deviation fades over", { unit: "h", min: 0 }),
        h("details", { open: d.yearly_swing !== 0 || d.spread_swing !== 0 }, h("summary", {}, "Yearly cycle"),
          this.number(d, "yearly_swing", "Rise at the yearly peak", { unit: d.unit }), this.number(d, "yearly_peak_day", "Day of the peak", { min: 0, max: 366, note: "Days after 1 January" }),
          this.number(d, "spread_swing", "More spread at its peak", { scale: 100, unit: "%", min: -99, max: 99 }), this.number(d, "spread_peak_day", "Day of the most spread", { min: 0, max: 366 })),
        this.checkbox(d, "fixed_start", "Start from a known deviation"), d.fixed_start ? this.number(d, "start_deviation", "Deviation at the start", { unit: d.unit }) : null,
        movement(d) === PLAIN ? this.observed(d) : null, this.number(d, "shift", "Push samples toward extremes", { min: -10, max: 10, note: "Importance sampling, in standard deviations per step. Finds rare events sooner; 0 is off." }),
        h("button", { type: "button", class: "danger", onclick: () => doc.remove([`driver:${d.id}`]) }, "Delete driver"))),
      h("button", { type: "button", onclick: () => { const d = doc.add("driver", { unit: "", sigma: 1, reversion_hours: 24, peak_hour: 15 }); d.name = `Driver ${d.id}`; doc.commit(); } }, "Add a driver"), this.regimes(),
      names.length > 1 ? this.section("Correlations", s.correlations.map((c) => h("fieldset", {}, h("legend", {}, "Correlation"), this.select(c, "a", "Between", names), this.select(c, "b", "And", names), this.number(c, "rho", "Correlation", { min: -1, max: 1 }), this.drop(s.correlations, c, "correlation"))),
        h("button", { type: "button", onclick: () => { s.correlations.push(create("Correlation", { a: names[0][0], b: names[1][0], rho: 0.5 })); doc.commit(); } }, "Add a correlation")) : null].flat();
  }
  moves(d) {
    const control = h("select", { onchange: () => { move(this.doc.study, d, +control.value); this.doc.commit(); } }, [[PLAIN, "One process"], [SWITCHING, "Regimes that switch"], [CLUSTERED, "Bursts (GARCH)"]].map(([v, t]) => h("option", { value: String(v) }, t)));
    control.value = String(movement(d));
    return control;
  }
  /** The regimes of the study, which all drivers with regimes share. */
  regimes() {
    const { doc } = this, s = doc.study, every = s.regime_hours, n = s.regimes.length;
    if (!n) return null;
    const chance = (r, i, j) => this.number(r.next, j, every ? (i === j ? "Stays" : `To ${s.regimes[j].name}`) : `Then ${s.regimes[j].name}`, { min: 0 });
    return this.section("Regimes", h("p", { class: "hint" }, every ? `Once every ${number(every)} h the weather stays in its regime or moves to another, by these chances.` : "The weather is in one of these at any time, for a random time that averages the days given. Drivers set to “Regimes” follow it."),
      s.regimes.map((r, i) => h("fieldset", {}, h("legend", {}, r.name || `Regime ${i + 1}`), this.text(r, "name", "Name"), every ? null : this.number(r, "days", "Lasts on average", { unit: "days", min: 0.001 }),
        r.next.length && (every || n > 2) ? r.next.map((_, j) => every || i !== j ? chance(r, i, j) : null) : null,
        n > 1 && n < 9 ? h("button", { class: "quiet", type: "button", onclick: () => { removeRegime(s, i); doc.commit(); } }, "Remove") : null)),
      !every && n > 2 && !s.regimes[0].next.length ? h("button", { type: "button", onclick: () => { for (const r of s.regimes) r.next = s.regimes.map((o) => +(o !== r)); doc.commit(); } }, "Set which regime follows which") : null,
      this.select(s, "start_regime", "The study starts in", [[0, "any, by their shares"], ...s.regimes.map((r, i) => [i + 1, r.name])]),
      n < MAX_REGIMES ? h("button", { type: "button", onclick: () => { addRegime(s); doc.commit(); } }, "Add a regime") : null);
  }
  /** What the driver does around its daily cycle: the shape of its distribution and that shape's numbers. */
  shape(d) {
    const x = d.distribution, { fields, signed } = FAMILIES[x.family], unit = d.unit, kind = movement(d);
    if (kind !== PLAIN) {
      const average = [this.number(d, "mean", "Average", { unit }), this.doubt(d)];
      if (kind === CLUSTERED) return [average, this.number(d, "sigma", "Typical deviation", { unit, min: 0, note: "One standard deviation, in the long run" }),
        this.number(d.garch, "alpha", "Effect of the last step", { min: 0, max: 1 }), this.number(d.garch, "gamma", "More after a fall", { min: -1, max: 2 }), this.number(d.garch, "beta", "Variance carried over", { min: 0, max: 1 }),
        this.number(d.garch, "hours", "Holds for steps of", { unit: "h", min: 1 / 60, max: 168, note: "Must be the length of a step of the study" })];
      return [average, d.regimes.map((r, i) => h("fieldset", {}, h("legend", {}, `In ${this.doc.study.regimes[i]?.name ?? "a deleted regime"}`), this.number(r, "level", "Above the average by", { unit }), this.number(r, "sigma", "Typical deviation", { unit, min: 0 }), this.number(r, "reversion_hours", "Fades over", { unit: "h", min: 0 })))];
    }
    const choice = h("select", { onchange: () => { assume(d, +choice.value); this.doc.commit(); } }, Object.entries(FAMILIES).filter(([v]) => +v !== Family.EMPIRICAL || x.family === Family.EMPIRICAL).map(([v, f]) => h("option", { value: v }, f.label)));
    choice.value = String(x.family);
    const row = this.row("Distribution", choice);
    if (x.family === Family.NORMAL) return [row, this.number(d, "mean", "Average", { unit }), this.doubt(d), this.number(d, "sigma", "Typical deviation", { unit, min: 0, note: "One standard deviation" })];
    const shift = d.mean ? this.number(d, "mean", "Added to it", { unit }) : null;
    if (x.family === Family.EMPIRICAL) return [row, shift, h("p", { class: "hint" }, `${x.quantiles.length} quantiles, from ${number(x.quantiles[0])} to ${number(x.quantiles.at(-1))} ${unit}. Values outside this range never occur.`)];
    return [row, this.number(x, "location", fields[0], { unit }), this.number(x, "scale", fields[1], { unit, min: 1e-9 }), fields[2] ? this.number(x, "shape", fields[2], signed ? { min: -5, max: 5 } : { min: 0.01 }) : null, shift];
  }
  observed(d) {
    return this.row("Known path", h("textarea", {
      rows: "2", placeholder: "Leave empty to simulate", value: d.observed.join(", "),
      onchange: (e) => {
        const parts = e.target.value.split(/[\s,;]+/).filter(Boolean), values = parts.map(Number), ok = values.every(Number.isFinite);
        e.target.setAttribute("aria-invalid", !ok);
        if (!ok) return this.actions.say("The known path must be a list of numbers.");
        d.observed = values;
        this.doc.commit(false);
      },
    }), null, "One value per step. The answer is then conditional on this path.");
  }
  question() {
    const { doc } = this, s = doc.study;
    const list = (conditions, add) => [conditions.map((c) => this.condition(conditions, c)),
      h("button", { type: "button", onclick: () => { conditions.push(create("Condition", add())); doc.commit(); } }, conditions.length ? "Add another condition" : "Add a condition")];
    return [h("h2", {}, "Probability that"), list(s.targets, () => ({ quantity: Quantity.UNSERVED_MW, threshold: 1 })),
      h("h2", {}, "Given that"), s.givens.length ? null : h("p", { class: "hint" }, "Nothing yet, so the answer covers every situation the drivers can produce."),
      list(s.givens, () => s.drivers.length ? { quantity: Quantity.DRIVER_VALUE, element: s.drivers[0].id, threshold: s.drivers[0].mean, comparison: Comparison.AT_MOST } : { quantity: Quantity.GENERATORS_OUT, threshold: 1 }),
      this.section("Simulation", this.checkbox(s.run, "ac", "Compute voltages and losses"),
        s.run.ac ? null : h("p", { class: "hint" }, "Off: lossless flows, many times faster. On: voltages, reactive power and voltage collapse."),this.number(s.run, "scenarios", "Scenarios", { min: 1, max: 1e8, whole: true }), this.number(s.run, "steps", "Time steps", { min: 1, max: 8784, whole: true }),
        this.number(s.run, "hours_per_step", "Length of a step", { unit: "h", min: 1 / 60, max: 168 }), this.number(s.run, "start_hour", "Starts at hour", { min: 0, max: 8784, note: "Of the year; 0 is midnight on 1 January" }), this.number(s.run, "seed", "Random seed", { min: 0, max: 4294967295, whole: true }),
        this.number(s.run, "failure_boost", "Boost rare failures", { min: 0, max: 1e6, note: "Makes failures this many times as likely in half of the scenarios and corrects for it. Finds rare joint outages sooner; 0 is off." }))].flat(2);
  }
  condition(list, c) {
    const q = QUANTITIES[c.quantity], unit = c.quantity === Quantity.DRIVER_VALUE ? this.doc.find("driver", c.element)?.unit : q.unit;
    const elements = q.kind ? [...(q.optional ? [[0, q.optional]] : []), ...this.names(q.kind)] : [];
    if (q.kind && !q.optional && !c.element && elements.length) c.element = elements[0][0];
    const quantity = this.row("Measure", h("select", { onchange: (e) => { c.quantity = +e.target.value; c.element = 0; const next = QUANTITIES[c.quantity]; if (next.ac) this.doc.study.run.ac = true; c.threshold = START[c.quantity] ?? 1; c.comparison = c.quantity === Quantity.BUS_VOLTAGE ? Comparison.AT_MOST : Comparison.AT_LEAST; if (next.flag || next.happens || next.regime) c.threshold = c.upper = 1, c.comparison = Comparison.AT_LEAST; if (next.regime) c.comparison = Comparison.BETWEEN; if (next.kind && !next.optional) c.element = this.names(next.kind)[0]?.[0] ?? 0; this.doc.commit(); } },
      Object.entries(QUANTITIES).filter(([v, { regime }]) => !regime || +v === c.quantity || this.doc.study.regimes.length).map(([v, { label }]) => h("option", { value: v, selected: +v === c.quantity }, label))));
    const is = h("select", { onchange: () => { c.comparison = +is.value; if (c.comparison === Comparison.BETWEEN && c.upper <= c.threshold) c.upper = c.threshold + Math.abs(c.threshold || 1) / 2; this.doc.commit(); } }, [[Comparison.AT_LEAST, "at least"], [Comparison.AT_MOST, "at most"], [Comparison.BETWEEN, "between"]].map(([v, t]) => h("option", { value: String(v) }, t)));
    is.value = String(c.comparison);
    return h("fieldset", { class: "card" }, h("legend", {}, describe(this.doc, c)), quantity,
      q.kind ? (elements.length ? this.select(c, "element", "Of", elements, true) : h("p", { class: "hint" }, "The study has none of these yet.")) : null,
      usesVoltage(c) && !this.doc.study.run.ac ? h("p", { class: "notice" }, "Turn on “Compute voltages and losses” below to use this.") : null,
      q.regime ? this.row("Is", this.regime(c)) : null,
      q.flag || q.happens || q.regime ? null : [this.row("Is", is),
        this.number(c, "threshold", c.comparison === Comparison.BETWEEN ? "From" : "Value", { unit, scale: q.scale ?? 1 }), c.comparison === Comparison.BETWEEN ? this.number(c, "upper", "To", { unit, scale: q.scale ?? 1 }) : null],
      this.select(c, "when", "When", Object.entries(WHEN), true), this.drop(list, c, "condition"));
  }

  regime(c) {
    const control = h("select", { onchange: () => { c.threshold = c.upper = +control.value; this.doc.commit(); } }, this.doc.study.regimes.map((r, i) => h("option", { value: String(i + 1) }, r.name)));
    control.value = String(c.threshold);
    return control;
  }

  results() {
    const { doc, actions } = this, r = actions.result;
    if (!r) return [h("h2", {}, "No results yet"), h("p", { class: "hint" }, "Run the study to see how likely your question is, and which lines carry the risk.")];
    const ran = actions.ranStudy, named = { study: ran, find: (kind, id) => ran[KINDS[kind]].find((e) => e.id === id) };
    const targets = ran.targets.map((c) => describe(named, c)), givens = ran.givens.map((c) => describe(named, c));
    const observed = ran.drivers.filter((d) => d.observed.length).map((d) => `${d.name} follows its known path`);
    const nothing = !r.given.events, e = r.joint;
    const out = [actions.stale ? h("p", { class: "notice" }, "The study has changed since this run. Run it again to update.") : null];
    if (nothing) return [...out, h("h2", {}, "No scenario met the givens"), h("p", {}, `None of ${r.scenarios.toLocaleString()} scenarios satisfied: ${givens.join("; ")}. Loosen that condition, push the driver toward it, or run more scenarios.`)];
    out.push(h("p", { class: "answer" }, e.events ? probability(e.probability) : `Below ${probability(e.upper_95)}`),
      h("p", {}, e.events ? `± ${e.probability >= 0.001 ? `${(e.standard_error * 100).toPrecision(2)}%` : probability(e.standard_error)} standard error. ` : "Never happened; this is an approximate 95% upper limit. ", `${e.events.toLocaleString()} of ${r.given.events.toLocaleString()} matching scenarios.`),
      h("p", {}, "Probability that ", h("b", {}, targets.join(" and ")), givens.length + observed.length ? [", given that ", h("b", {}, [...givens, ...observed].join(" and "))] : "", "."));
    const product = this.product(r, ran, named, givens, observed);
    if (product) out.push(product);
    if (targets.length > 1) out.push(this.section("Each condition alone", r.targets.map((t, i) => this.bar(targets[i], t.probability))));
    if (ran.drivers.some((d) => d.shift) || ran.run.failure_boost > 1) out.push(h("p", { class: r.effective_samples < 100 ? "notice" : "hint" }, `Importance sampling: worth ${Math.round(r.effective_samples).toLocaleString()} equal samples; the largest weight is ${percent(r.largest_weight_share)} of the total.${r.effective_samples < 100 ? " Too few to trust; use a smaller push or boost." : ""}`));
    if (r.joint_by_step.length > 1) {
      const top = Math.max(...r.joint_by_step), hours = r.joint_by_step.map((_, i) => hour(ran.run, i));
      out.push(this.section("When all conditions hold at once", chart({ x: hours, lines: [{ y: r.joint_by_step }], yRange: [0, top || 1], xText: (v) => `${v} h`, yText: axis, label: "Probability in each step",
        rest: `Highest: ${probability(top)} at hour ${hours[r.joint_by_step.indexOf(top)]}`, say: (i) => `Hour ${hours[i]}: ${probability(r.joint_by_step[i])}` })));
    }
    r.outcomes.forEach((o, i) => { const q = QUANTITIES[ran.targets[i].quantity]; if (!q.flag && !q.happens && !q.regime) out.push(this.range(named, ran.targets[i], o, ran.run)); });
    const factors = this.factors(r, ran, named);
    if (factors) out.push(factors);
    if (r.responses.length) out.push(this.responses(r, named));
    out.push(this.section("Energy not served", h("p", {}, `${+r.expected_unserved_mwh.toPrecision(3)} MWh expected; some load is cut in ${r.unserved.events ? probability(r.unserved.probability) : "none"} of scenarios.`)));
    if (ran.run.ac) {
      const low = [...r.buses].sort((a, b) => a.mean_lowest_voltage - b.mean_lowest_voltage).slice(0, 5);
      out.push(this.section("Voltage", h("p", {}, r.collapse.events ? `No stable voltage in ${probability(r.collapse.probability)} of scenarios at some point. Load in them still counts as served.` : "Every scenario had a voltage solution."),
        r.collapse.events < r.given.events && h("table", {}, h("thead", {}, h("tr", {}, ["Lowest buses", "Average low"].map((t) => h("th", { scope: "col" }, t)))),
          h("tbody", {}, low.map((b) => h("tr", {}, h("td", {}, h("button", { type: "button", class: "link", onclick: () => actions.focus(`bus:${b.id}`) }, named.find("bus", b.id)?.name ?? `#${b.id}`)), h("td", {}, `${b.mean_lowest_voltage.toFixed(3)} pu`)))))));
    }
    if (r.branches.length) {
      const modes = [["loading", "Peak loading"], ["overload", "Overload risk"], ["out", "Outage risk"], ["", "Nothing"]];
      const choose = h("select", { onchange: (ev) => actions.paintBy(ev.target.value) }, modes.map(([v, t]) => h("option", { value: v }, t)));
      choose.value = actions.mode;
      const rows = [...r.branches].sort((a, b) => b.mean_peak_loading - a.mean_peak_loading).slice(0, 15);
      out.push(this.section("Lines and transformers", this.row("Colour the sheet by", choose), h("table", {}, h("thead", {}, h("tr", {}, ["Name", "Peak loading", "Overload", "Out", "Answer if out"].map((t) => h("th", { scope: "col" }, t)))),
        h("tbody", {}, rows.map((b) => h("tr", {}, h("td", {}, h("button", { type: "button", class: "link", onclick: () => actions.focus(`branch:${b.id}`) }, named.find("branch", b.id)?.name ?? `#${b.id}`)), h("td", {}, percent(b.mean_peak_loading)), h("td", {}, probability(b.overload_probability)), h("td", {}, probability(b.out_probability)), h("td", {}, b.out_probability ? probability(b.joint_if_out) : "–"))))),
      r.branches.length > 15 ? h("p", { class: "hint" }, `The 15 most loaded of ${r.branches.length}.`) : null));
    }
    if (r.generators.length) {
      const rows = [...r.generators].sort((a, b) => b.out_probability * b.joint_if_out - a.out_probability * a.joint_if_out || b.out_probability - a.out_probability).slice(0, 10);
      out.push(this.section("Generators", h("table", {}, h("thead", {}, h("tr", {}, ["Name", "Out", "Answer if out"].map((t) => h("th", { scope: "col" }, t)))),
        h("tbody", {}, rows.map((g) => h("tr", {}, h("td", {}, h("button", { type: "button", class: "link", onclick: () => actions.focus(`generator:${g.id}`) }, named.find("generator", g.id)?.name ?? `#${g.id}`)), h("td", {}, probability(g.out_probability)), h("td", {}, g.out_probability ? probability(g.joint_if_out) : "–"))))),
      h("p", { class: "hint" }, "Out at some point, and the probability asked for in those scenarios.")));
    }
    if (r.cascade_limit_hits) out.push(h("p", { class: "notice" }, `${r.cascade_limit_hits} scenario steps were still tripping after 20 rounds and stopped there.`));
    out.push(h("p", { class: "hint" }, `${r.scenarios.toLocaleString()} scenarios in ${r.elapsed_seconds.toFixed(2)} s on ${r.threads} threads (${r.instruction_set.toUpperCase()}).`));
    return out;
  }
  /** P(X, Y) = P(X | Y) P(Y), with what the uncertain numbers leave open. */
  product(r, ran, named, givens, observed) {
    const ranged = r.joint_range.high > 0 || r.both_range.high > 0;
    if (!givens.length && !ranged) return null;
    const span = (c) => `${probability(c.low)} to ${probability(c.high)}`;
    const row = (name, e, c) => h("tr", {}, h("td", {}, name), h("td", {}, e.events ? probability(e.probability) : `below ${probability(e.upper_95)}`), ranged ? h("td", {}, span(c)) : null);
    const path = observed.length ? " Known paths are taken as given and have no probability of their own." : "";
    return this.section(givens.length ? "Success and stress" : "How sure this is",
      h("table", { class: "product" }, h("thead", {}, h("tr", {}, ["", "Probability", ...(ranged ? ["90% credible"] : [])].map((t) => h("th", { scope: "col" }, t)))),
        h("tbody", {}, givens.length ? [row("P(Y)  the givens", r.given, r.given_range), row("P(X | Y)  the question", r.joint, r.joint_range), row("P(X, Y)  both", r.both, r.both_range)] : row("P(X)  the question", r.joint, r.joint_range))),
      givens.length ? h("p", { class: "hint" }, `P(X, Y) = P(X | Y) × P(Y).${path}`) : path ? h("p", { class: "hint" }, path.trim()) : null,
      ranged ? h("p", { class: "hint" }, `The range is what the data leave open about the model's numbers (± ${probability(r.joint_range.parameter_sd)}). More scenarios only reduce the sampling error of ± ${probability(r.joint_range.sampling_error)}.`) : null);
  }
  /** The stress of one driver, how success depends on it, and their product. */
  factors(r, ran, named) {
    if (!r.factors.length) return null;
    const given = ran.givens.find((c) => c.quantity === Quantity.DRIVER_VALUE)?.element, best = (given && r.factors.some((f) => f.driver === given) ? given : r.responses[0]?.driver) ?? r.factors[0].driver;
    const body = h("div", {}), control = h("select", { onchange: () => draw(+control.value) }, r.factors.map((f) => h("option", { value: String(f.driver) }, named.find("driver", f.driver).name)));
    const draw = (id) => {
      const f = r.factors.find((o) => o.driver === id), d = named.find("driver", id), unit = d.unit ? ` ${d.unit}` : "", n = f.stress.length;
      const x = f.stress.map((_, i) => (f.edge[i] + f.edge[i + 1]) / 2), both = f.stress.map((p, i) => p * f.success[i]), total = both.reduce((a, b) => a + b, 0);
      const bin = (i) => i === 0 ? `below ${number(f.edge[1], 3)}${unit}` : i === n - 1 ? `above ${number(f.edge[i], 3)}${unit}` : `${number(f.edge[i], 3)} to ${number(f.edge[i + 1], 3)}${unit}`;
      const what = `${WORD[f.summary].toLowerCase()} ${d.name.toLowerCase()}`, seen = f.stress.map((p) => p > 0), known = x.map((_, i) => i).filter((i) => seen[i]);
      body.replaceChildren(
        chart({ x, bars: f.stress, part: both, yRange: [0, Math.max(...f.stress)], xText: (v) => number(v), yText: axis, height: 130, label: `Probability of each ${what}, and of success with it`,
          rest: `By ${what}${unit && `, in${unit}`}`, say: (i) => `${bin(i)}: stress ${probability(f.stress[i])} × success ${probability(f.success[i])} = ${probability(both[i])}` }),
        h("p", { class: "key" }, h("i"), "Stress and success", h("i", { class: "whole" }), "Stress without success"),
        chart({ x: known.map((i) => x[i]), lines: [{ y: known.map((i) => f.success[i]) }], yRange: [0, 1], xText: (v) => number(v), yText: percent, height: 110, label: `Probability of success by ${what}`,
          rest: "Probability of success under each stress", say: (i) => `${bin(known[i])}: success in ${probability(f.success[known[i]])}` }),
        h("p", {}, `The filled parts add up to ${probability(total)}: success over all weather, whatever the givens.`),
        h("details", {}, h("summary", {}, "As a table"), h("table", {}, h("thead", {}, h("tr", {}, [`${WORD[f.summary]}`, "Stress", "Success", "Product"].map((t) => h("th", { scope: "col" }, t)))),
          h("tbody", {}, x.map((_, i) => h("tr", {}, h("td", {}, bin(i)), h("td", {}, probability(f.stress[i])), h("td", {}, seen[i] ? probability(f.success[i]) : "–"), h("td", {}, probability(both[i]))))))));
    };
    control.value = String(best);
    draw(best);
    return this.section("Stress × success", r.factors.length > 1 ? this.row("By", control) : null, body);
  }
  bar(label, p) {
    const fill = h("i");
    fill.style.setProperty("--p", `${Math.min(100, p * 100)}%`);  // a style attribute would break the page's security policy
    return h("div", { class: "bar" }, h("span", {}, label), h("b", {}, probability(p)), fill);
  }
  /** What the quantity of a target does: its range over time, and the chance of passing any other value. */
  range(named, c, o, run) {
    const q = QUANTITIES[c.quantity], unit = c.quantity === Quantity.DRIVER_VALUE ? named.find("driver", c.element)?.unit ?? "" : q.unit ?? "", of = (list) => list.map((v) => v * (q.scale ?? 1));
    const say = (v) => `${number(v)}${unit && unit !== "%" ? " " : ""}${unit}`, between = c.comparison === Comparison.BETWEEN, atLeast = c.comparison === Comparison.AT_LEAST;
    const item = c.element ? named.find(q.kind, c.element)?.name : "", title = c.quantity === Quantity.DRIVER_VALUE ? item : `${q.label}${item ? ` of ${item}` : ""}`;
    const limits = of(between ? [c.threshold, c.upper] : [c.threshold]), parts = [];
    if (o.middle.length > 1) {
      const [low, middle, high] = [o.low, o.middle, o.high].map(of), x = middle.map((_, i) => hour(run, i));
      parts.push(chart({ x, band: [low, high], lines: [{ y: middle }], marks: limits.map((y) => ({ y, text: say(y) })), xText: (v) => `${v} h`, yText: (v) => number(v), label: `Range of ${title} over time`,
        rest: "Line: median. Band: the middle 90% of scenarios. Dashed: the value asked about.", say: (i) => `Hour ${x[i]}: ${say(middle[i])}, 90% between ${say(low[i])} and ${say(high[i])}` }));
    }
    const v = of(o.quantiles), last = v.length - 1;
    if (v.length && v[0] < v[last]) {
      const at = (p) => say(v[Math.round(p * last)]), any = c.when === When.ANY_STEP, p = v.map((x) => atLeast ? 1 - v.indexOf(x) / last : v.lastIndexOf(x) / last);
      const which = c.when === When.LAST_STEP ? "Last value" : between ? `Value ${any ? "nearest to" : "farthest from"} the middle of the range` : any === atLeast ? "Highest value" : "Lowest value";
      parts.push(h("p", {}, `${which} in a scenario: median ${at(0.5)}, 90% between ${at(0.05)} and ${at(0.95)}.`));
      if (!between) parts.push(chart({ x: v, lines: [{ y: p }], yRange: [0, 1], marks: limits.map((x) => ({ x, text: say(x) })), xText: (x) => number(x), yText: percent, label: `Probability by value of ${title}`, height: 110,
        rest: "Probability, had you asked about another value", say: (i) => `${atLeast ? "≥" : "≤"} ${say(v[i])} ${WHEN[c.when]}: ${percent(p[i])}` }));
    }
    return parts.length ? this.section(title, parts) : null;
  }
  /** How the answer depends on each driver. */
  responses(r, named) {
    const shown = r.responses.filter((x) => x.share >= 0.005).slice(0, 4);
    return this.section("What the answer depends on", shown.length ? null : h("p", { class: "hint" }, "No driver alone changes it noticeably."), shown.map((x) => {
      const d = named.find("driver", x.driver), unit = d.unit ? ` ${d.unit}` : "", name = `${WORD[x.summary]} ${d.name.toLowerCase()}`;
      return h("div", {}, h("p", {}, h("b", {}, name), ` explains ${percent(x.share)} of whether it happens.`), chart({ x: x.value, lines: [{ y: x.probability }], yRange: [0, Math.max(...x.probability) || 1], xText: (v) => number(v), yText: axis, label: `Probability by ${name.toLowerCase()}`, height: 110,
        rest: `Probability by ${name.toLowerCase()}${unit && `, in${unit}`}`, say: (i) => `Near ${number(x.value[i], 3)}${unit}: ${probability(x.probability[i])}` }));
    }));
  }
}
const WORD = { [Summary.MEAN]: "Average", [Summary.LOWEST]: "Lowest", [Summary.HIGHEST]: "Highest" };
/** Probabilities on an axis: round, so short. */
const axis = (p) => p === 0 || p >= 1e-4 ? `${+(p * 100).toPrecision(3)}%` : p.toExponential(0);
