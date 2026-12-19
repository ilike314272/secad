// The forms and results beside the diagram. User text always goes in through textContent or value.
import { BranchKind, Comparison, Quantity, Side } from "./schema.js";
import { KINDS, QUANTITIES, SIDES, WHEN, describe, usesVoltage } from "./model.js";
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
  e.append(...children.flat().filter((c) => c !== null && c !== undefined && c !== false));
  return e;
}

export function probability(p) {
  if (p === 0) return "0%";
  if (p >= 0.001) return `${(p * 100).toPrecision(p > 0.9995 ? 5 : 3)}%`;
  const power = Math.floor(Math.log10(p));
  return `${(p / 10 ** power).toFixed(1)} × 10${[...String(power)].map((c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c] ?? "⁻").join("")}`;
}
const percent = (v) => `${(v * 100).toFixed(v < 0.1 && v > 0 ? 1 : 0)}%`;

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
        this.number(e, "reference", "This value", { unit: unitOf(e.driver) }), this.drop(list, e, "effect"))),
      drivers.length ? h("button", { type: "button", onclick: () => { list.push(create("Effect", { driver: drivers[0][0], ...start })); this.doc.commit(); } }, "Add a weather effect")
        : h("p", { class: "hint" }, "Add a driver on the Weather tab to link it here."));
  }
  reliability(r) {
    return [
      this.section("Failure and repair",
        this.number(r, "failures_per_year", "Failures per year", { min: 0, note: "In normal conditions, before the effects below" }),
        this.number(r, "repair_hours", "Mean repair time", { unit: "h", min: 0, note: "0 means no repair during the study" }), this.checkbox(r, "starts_out", "Out of service at the start")),
      this.effects(r.effects, "Weather effect on failures", { word: "Log failure rate", start: { coefficient: 0.1, side: Side.BELOW } }),
      h("details", { open: r.wear_effect !== 0 }, h("summary", {}, "Wear over time"),
        this.number(r, "initial_wear", "Wear at the start"), this.number(r, "wear_per_day", "Average wear per day"),
        this.number(r, "wear_sigma", "Random variation after one day", { min: 0 }), this.number(r, "wear_effect", "Log failure rate per unit of wear")),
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
      h("p", { class: "hint" }, "Each follows a daily cycle plus a random deviation that fades over time. Elements react to them through their effects."),
      s.drivers.map((d) => h("details", { class: "card", open: s.drivers.length < 4 }, h("summary", {}, d.name || "Driver"), this.text(d, "name", "Name"), this.text(d, "unit", "Unit"),
        this.number(d, "mean", "Average", { unit: d.unit }), this.number(d, "daily_swing", "Rise at the daily peak", { unit: d.unit }), this.number(d, "peak_hour", "Hour of the peak", { min: 0, max: 24 }),
        this.number(d, "sigma", "Typical deviation", { unit: d.unit, min: 0, note: "One standard deviation" }), this.number(d, "reversion_hours", "Deviation fades over", { unit: "h", min: 0 }),
        this.checkbox(d, "fixed_start", "Start from a known deviation"), d.fixed_start ? this.number(d, "start_deviation", "Deviation at the start", { unit: d.unit }) : null,
        this.observed(d), this.number(d, "shift", "Push samples toward extremes", { min: -10, max: 10, note: "Importance sampling, in standard deviations per step. Finds rare events sooner; 0 is off." }),
        h("button", { type: "button", class: "danger", onclick: () => doc.remove([`driver:${d.id}`]) }, "Delete driver"))),
      h("button", { type: "button", onclick: () => { const d = doc.add("driver", { unit: "", sigma: 1, reversion_hours: 24, peak_hour: 15 }); d.name = `Driver ${d.id}`; doc.commit(); } }, "Add a driver"),
      names.length > 1 ? this.section("Correlations", s.correlations.map((c) => h("fieldset", {}, h("legend", {}, "Correlation"), this.select(c, "a", "Between", names), this.select(c, "b", "And", names), this.number(c, "rho", "Correlation", { min: -1, max: 1 }), this.drop(s.correlations, c, "correlation"))),
        h("button", { type: "button", onclick: () => { s.correlations.push(create("Correlation", { a: names[0][0], b: names[1][0], rho: 0.5 })); doc.commit(); } }, "Add a correlation")) : null].flat();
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
        this.number(s.run, "hours_per_step", "Length of a step", { unit: "h", min: 1 / 60, max: 168 }), this.number(s.run, "start_hour", "Starts at hour", { min: 0, max: 8784 }), this.number(s.run, "seed", "Random seed", { min: 0, max: 4294967295, whole: true }),
        this.number(s.run, "failure_boost", "Boost rare failures", { min: 0, max: 1e6, note: "Makes failures this many times as likely in half of the scenarios and corrects for it. Finds rare joint outages sooner; 0 is off." }))].flat(2);
  }
  condition(list, c) {
    const q = QUANTITIES[c.quantity], unit = c.quantity === Quantity.DRIVER_VALUE ? this.doc.find("driver", c.element)?.unit : q.unit;
    const elements = q.kind ? [...(q.optional ? [[0, q.optional]] : []), ...this.names(q.kind)] : [];
    if (q.kind && !q.optional && !c.element && elements.length) c.element = elements[0][0];
    const quantity = this.row("Measure", h("select", { onchange: (e) => { c.quantity = +e.target.value; c.element = 0; const next = QUANTITIES[c.quantity]; if (next.ac) this.doc.study.run.ac = true; if (c.quantity === Quantity.BUS_VOLTAGE) c.threshold = 0.9, c.comparison = Comparison.AT_MOST; if (next.flag || next.happens) c.threshold = 1, c.comparison = Comparison.AT_LEAST; if (next.kind && !next.optional) c.element = this.names(next.kind)[0]?.[0] ?? 0; this.doc.commit(); } },
      Object.entries(QUANTITIES).map(([v, { label }]) => h("option", { value: v, selected: +v === c.quantity }, label))));
    return h("fieldset", { class: "card" }, h("legend", {}, describe(this.doc, c)), quantity,
      q.kind ? (elements.length ? this.select(c, "element", "Of", elements, true) : h("p", { class: "hint" }, "The study has none of these yet.")) : null,
      usesVoltage(c) && !this.doc.study.run.ac ? h("p", { class: "notice" }, "Turn on “Compute voltages and losses” below to use this.") : null,
      q.flag || q.happens ? null : [this.select(c, "comparison", "Is", [[Comparison.AT_LEAST, "at least"], [Comparison.AT_MOST, "at most"]], true), this.number(c, "threshold", "Value", { unit, scale: q.scale ?? 1 })],
      this.select(c, "when", "When", Object.entries(WHEN), true), this.drop(list, c, "condition"));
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
    if (targets.length > 1) out.push(this.section("Each condition alone", r.targets.map((t, i) => this.bar(targets[i], t.probability))));
    if (givens.length) out.push(h("p", { class: "hint" }, `The givens hold in ${probability(r.given.probability)} of all situations.`));
    if (ran.drivers.some((d) => d.shift) || ran.run.failure_boost > 1) out.push(h("p", { class: r.effective_samples < 100 ? "notice" : "hint" }, `Importance sampling: worth ${Math.round(r.effective_samples).toLocaleString()} equal samples; the largest weight is ${percent(r.largest_weight_share)} of the total.${r.effective_samples < 100 ? " Too few to trust; use a smaller push or boost." : ""}`));
    if (r.joint_by_step.length > 1) out.push(this.section("When all conditions hold at once", this.chart(r.joint_by_step, ran.run)));
    out.push(this.section("Unserved load", h("p", {}, `${+r.expected_unserved_mwh.toPrecision(3)} MWh expected; some load is cut in ${r.unserved.events ? probability(r.unserved.probability) : "none"} of scenarios.`)));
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
      out.push(this.section("Lines and transformers", this.row("Colour the sheet by", choose), h("table", {}, h("thead", {}, h("tr", {}, ["Name", "Peak loading", "Overload", "Out"].map((t) => h("th", { scope: "col" }, t)))),
        h("tbody", {}, rows.map((b) => h("tr", {}, h("td", {}, h("button", { type: "button", class: "link", onclick: () => actions.focus(`branch:${b.id}`) }, named.find("branch", b.id)?.name ?? `#${b.id}`)), h("td", {}, percent(b.mean_peak_loading)), h("td", {}, probability(b.overload_probability)), h("td", {}, probability(b.out_probability)))))),
      r.branches.length > 15 ? h("p", { class: "hint" }, `The 15 most loaded of ${r.branches.length}.`) : null));
    }
    if (r.generators.length) out.push(this.section("Generators out at some point", [...r.generators].sort((a, b) => b.out_probability - a.out_probability).slice(0, 10).map((g) => this.bar(named.find("generator", g.id)?.name ?? `#${g.id}`, g.out_probability))));
    if (r.cascade_limit_hits) out.push(h("p", { class: "notice" }, `${r.cascade_limit_hits} scenario steps were still tripping after 20 rounds and stopped there.`));
    out.push(h("p", { class: "hint" }, `${r.scenarios.toLocaleString()} scenarios in ${r.elapsed_seconds.toFixed(2)} s on ${r.threads} threads (${r.instruction_set.toUpperCase()}).`));
    return out;
  }
  bar(label, p) {
    const fill = h("i");
    fill.style.setProperty("--p", `${Math.min(100, p * 100)}%`);  // a style attribute would break the page's security policy
    return h("div", { class: "bar" }, h("span", {}, label), h("b", {}, probability(p)), fill);
  }
  chart(values, run) {
    const W = 300, H = 96, NS = "http://www.w3.org/2000/svg", top = Math.max(...values) || 1;
    const x = (i) => ((i + 0.5) / values.length) * W, y = (v) => H - 4 - (v / top) * (H - 12);
    const make = (tag, attributes) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(attributes)) e.setAttribute(k, v); return e; };
    const svg = make("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": `Highest ${probability(top)}` }), line = values.map((v, i) => `${x(i)},${y(v)}`).join(" ");
    const mark = make("line", { y1: 0, y2: H, class: "cursor", visibility: "hidden" });
    svg.append(make("polygon", { points: `${x(0)},${H - 4} ${line} ${x(values.length - 1)},${H - 4}`, class: "area" }), make("polyline", { points: line, class: "curve" }), mark);
    const hour = (i) => +(run.start_hour + i * run.hours_per_step).toFixed(2), say = h("p", { class: "hint" }), rest = `Hour ${hour(0)} to ${hour(values.length - 1)}; highest ${probability(top)}`;
    say.textContent = rest;
    svg.addEventListener("pointermove", (e) => {
      const b = svg.getBoundingClientRect(), i = Math.max(0, Math.min(values.length - 1, Math.floor(((e.clientX - b.left) / b.width) * values.length)));
      for (const k of ["x1", "x2"]) mark.setAttribute(k, x(i));
      mark.setAttribute("visibility", "visible");
      say.textContent = `Hour ${hour(i)}: ${probability(values[i])}`;
    });
    svg.addEventListener("pointerleave", () => { mark.setAttribute("visibility", "hidden"); say.textContent = rest; });
    return h("div", {}, svg, say);
  }
}
