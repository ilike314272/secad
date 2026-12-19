// The dialog that fits a driver, or the wear of a component, to a data file.
import { FAMILIES } from "./model.js";
import { chart } from "./charts.js";
import { h, number, percent } from "./panels.js";
import { Model, Movement } from "./schema.js";
import { create, decode, encode } from "./wire.js";

const SHAPES = [["auto", "Best of all shapes"], ["normal", "Normal"], ["empirical", "The data's own shape"], ["lognormal", "Lognormal"], ["weibull", "Weibull"], ["gamma", "Gamma"], ["gumbel", "Gumbel"], ["gev", "Extreme value"], ["student", "Student"]];
const NAMES = Object.fromEntries(SHAPES);
const LIMIT = 7.5e6;  // the server takes 8 MB
const days = (v) => Number.isFinite(v) ? `${Math.round(v).toLocaleString()} days` : "maybe never";

/** Opens the dialog for a driver, or for a component's reliability. A wear model is copied into it; `done` gets the result of either. */
export function fitDialog(model, target, title, api, done) {
  const wear = model === Model.WEAR_MODEL, dialog = document.getElementById("model");
  const q = create("FitRequest", { model, distribution: "auto", limit: wear ? target.wear_limit : 0 });
  let result = null, chosen = 0, newest = 0;
  const status = h("p", { role: "status", class: "hint" }, wear ? "A CSV file with a column of times and one of readings. It may also name the unit, flag the first reading after maintenance, and hold conditions such as load that affect a reading."
    : "A CSV file with a column of times and one of values. Dates or hours both work; empty cells are gaps.");
  const options = h("div", { class: "stack" }), report = h("div", { class: "stack" }), use = h("button", { type: "button", class: "primary", disabled: true, onclick: apply }, "Use this fit");
  const file = h("input", { type: "file", accept: ".csv,.txt,.tsv", onchange: async () => {
    const [f] = file.files;
    if (!f) return;
    if (f.size > LIMIT) return fail("This file is larger than 7.5 MB. Use fewer columns, or a longer time step.");
    Object.assign(q, { csv: await f.text(), column: "", time: "", unit: "", maintenance: "", covariate: "" });
    options.replaceChildren();
    ask();
  } });
  dialog.replaceChildren(h("h2", { id: "model-title" }, title), h("label", { class: "button" }, "Choose a CSV file", file), status, options, report,
    h("div", { class: "actions" }, use, h("button", { type: "button", onclick: () => dialog.close() }, "Cancel")));
  dialog.showModal();

  function fail(message) {
    ++newest;
    status.textContent = message;
    status.className = "notice";
    report.replaceChildren();
    use.disabled = true;
  }
  async function ask() {
    const turn = ++newest;
    status.className = "hint";
    status.textContent = "Fitting…";
    use.disabled = true;
    try {
      const r = decode("FitResult", await api("POST", "/api/fit", encode("FitRequest", q)));
      if (turn !== newest) return;  // a later choice is being fitted
      result = r;
      chosen = 0;
      q.column = r.column;
      controls();
      if (!r.column) { status.textContent = "Choose the column to fit."; report.replaceChildren(); return; }
      show();
      use.disabled = false;
    } catch (e) {
      if (turn === newest) fail(e.message);
    }
  }
  function choice(label, key, list) {
    const s = h("select", { onchange: () => { q[key] = typeof q[key] === "number" ? +s.value : s.value; ask(); } }, list.map(([v, t]) => h("option", { value: v }, t)));
    s.value = String(q[key]);
    return h("label", { class: "field" }, h("span", {}, label), s);
  }
  function controls() {
    const names = (list) => list.map((c) => [c, c]), none = (text) => [["", text]], focus = [...options.querySelectorAll("select, input")].indexOf(document.activeElement);
    options.replaceChildren(choice(wear ? "Readings" : "Values", "column", [...(q.column ? [] : none("Choose")), ...names(result.columns)]),
      ...(wear ? [
        choice("Unit", "unit", [...none("All one unit"), ...names([...result.labels, ...result.columns])]),
        choice("Maintenance flag", "maintenance", [...none("No maintenance"), ...names(result.columns)]),
        choice("Remove the effect of", "covariate", [...none("Nothing"), ...names(result.columns.filter((c) => c !== q.column))]),
        h("label", { class: "field" }, h("span", {}, "Worn out at"), h("input", { type: "number", min: "0", step: "any", value: String(q.limit), onchange: (e) => { const v = e.target.valueAsNumber; if (v >= 0) { q.limit = v; ask(); } } })),
      ] : [
        choice("Deviation moves as", "movement", [[Movement.PLAIN, "One process"], [Movement.REGIMES, "Regimes that switch"], [Movement.GARCH, "Bursts (GARCH)"], [Movement.BEST, "Whichever fits best"]]),
        ...(q.movement === Movement.PLAIN && !q.yearly ? [choice("Shape of the deviation", "distribution", SHAPES)] : []),
        h("label", { class: "check" }, h("input", { type: "checkbox", checked: !q.no_cycle, onchange: (e) => { q.no_cycle = !e.target.checked; ask(); } }), "With a daily cycle"),
        h("label", { class: "check" }, h("input", { type: "checkbox", checked: q.yearly, onchange: (e) => { q.yearly = e.target.checked; ask(); } }), "With a yearly cycle"),
      ]));
    options.querySelectorAll("select, input")[focus]?.focus();
  }
  const table = (head, rows) => h("table", {}, h("thead", {}, h("tr", {}, head.map((t) => h("th", { scope: "col" }, t)))), h("tbody", {}, rows.map((r) => h("tr", {}, r.map((c) => h("td", {}, c))))));
  function show() {
    const r = result;
    const moving = !wear && (q.movement !== Movement.PLAIN || q.yearly);
    status.textContent = `${r.count.toLocaleString()} ${wear ? "readings" : "values"}, times from “${r.time}”.${wear || moving ? "" : ` They tell as much as ${Math.round(r.effective).toLocaleString()} independent ones.`}`;
    const out = [table(["", "Estimate", "Standard error"], r.parameters.map((p) => [p.name, number(p.value), p.error ? `± ${number(p.error, 2)}` : "–"]))];
    if (!wear) {
      const width = (r.high - r.low) / r.seen.length, x = r.seen.map((_, i) => r.low + (i + 0.5) * width), fitted = r.expected.length > 0;
      out.unshift(h("h3", {}, moving ? `Movement: ${r.candidates.find((c) => (c.name === "GARCH") === r.driver.garch.hours > 0 && (c.name[0] === String(r.regimes.length)) === r.regimes.length > 0).name}` : `Distribution: ${FAMILIES[r.driver.distribution.family].label.split(" (")[0].toLowerCase()}`),
        chart({ x, bars: r.seen, lines: fitted ? [{ y: r.expected, class: "curve second" }] : [], yRange: [0, Math.max(...r.seen, ...r.expected)], xText: (v) => number(v), yText: percent, label: "Distribution of the data", height: 130,
          rest: moving ? "Share of deviations from the cycles in each range" : "Share of values in each range, without the daily cycle", say: (i) => `${number(x[i] - width / 2)} to ${number(x[i] + width / 2)}: ${percent(r.seen[i])} of the data${fitted ? `, ${percent(r.expected[i])} by the fit` : ""}` }),
        fitted ? h("p", { class: "key" }, h("i"), "Data", h("i", { class: "dash second" }), "Fit") : null);
      const off = Math.abs(r.coverage - 0.9) > 0.07;
      if (r.coverage >= 0) out.push(h("p", { class: off ? "notice" : "hint" }, `A 90% band ${moving ? "for the next value, " : ""}fitted on the first 70% of the data covers ${percent(r.coverage)} of the rest.${off && !moving ? " The data may drift or have a yearly cycle." : ""}`));
      if (r.regimes.length) out.push(table(["Regime", "From average", "Spread", "Days at a time"], r.regimes.map((g, i) => [g.name, number(r.driver.regimes[i].level, 3), number(r.driver.regimes[i].sigma, 3), number(g.days, 3)])),
        h("p", { class: "hint" }, "Using it replaces the regimes of the study."));
      if (r.candidates.length > 1) out.push(h("details", {}, h("summary", {}, moving ? "Compare movements" : "Compare shapes"), table([moving ? "Movement" : "Shape", `${moving ? "BIC" : "AIC"} above the best`, "Largest gap"], r.candidates.map((c) => [NAMES[c.name] ?? c.name, (c.aic - r.candidates[0].aic).toFixed(1), percent(c.distance)]))));
    } else {
      const left = h("p"), pick = h("select", { onchange: () => { chosen = +pick.value; life(); } }, r.units.map((u, i) => h("option", { value: String(i) }, u.name || "a new unit")));
      const life = () => {
        const u = r.units[chosen];
        left.textContent = `Wears ${number(u.rate)} ± ${number(u.error, 2)} per day${u.name ? `, now at ${number(u.last)}` : ""}.${u.life.length ? ` Worn out in ${days(u.life[1])} (median); 5% chance within ${days(u.life[0])}, 95% within ${days(u.life[2])}.` : " Enter a limit to see the remaining life."}`;
      };
      pick.value = String(chosen);
      life();
      out.push(r.units.length > 1 ? h("label", { class: "field" }, h("span", {}, "This component is"), pick) : null, left);
      out.push(h("p", { class: "hint" }, r.wear.wear_process ? "The readings never fall, and a process that only rises (gamma) describes them best." : "A steady drift with random noise (Wiener process) describes the readings."), h("p", { class: "hint" }, "Using it replaces the wear settings of this component, including the effect of wear on the failure rate."));
    }
    report.replaceChildren(...out.filter(Boolean));
  }
  function apply() {
    const r = result;
    if (wear) {
      const u = r.units[chosen];
      Object.assign(target, { wear_process: r.wear.wear_process, wear_per_day: u.rate, wear_per_day_error: u.error, wear_sigma: r.wear.wear_sigma, wear_limit: q.limit, initial_wear: u.last, wear_effect: 0 });
    }
    dialog.close();
    done(r);
  }
}
