// Small line and bar charts. Each has an axis, a crosshair that reads out values, and a line of text.
import { h } from "./panels.js";

const NS = "http://www.w3.org/2000/svg", W = 320, LEFT = 46, RIGHT = 8, TOP = 8, BOTTOM = 20;

function make(tag, attributes, text) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attributes)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
}
/** Round positions that cover the range. */
export function ticks(low, high, most = 4) {
  if (!(high > low)) return [low];
  const raw = (high - low) / most, unit = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].find((m) => m * unit >= raw * 0.999) * unit;
  const out = [];
  for (let i = Math.ceil(low / step - 1e-9); i * step <= high + step * 1e-9; ++i) out.push(+(i * step).toPrecision(12));
  return out;
}

/**
 * x: one position per point. lines: [{y, class}]. band: [low, high] arrays. bars: one height per point; part: the filled part of each.
 * marks: [{x or y, text}] reference lines. say(i): the read-out of point i; rest: the text without a pointer.
 */
export function chart({ x, lines = [], band, bars, part, marks = [], yRange, xText = String, yText = String, say, rest, label, height = 120 }) {
  const all = [...lines.flatMap((l) => l.y), ...(band ? band.flat() : []), ...(bars ?? []), ...marks.filter((m) => "y" in m).map((m) => m.y)];
  const half = bars && x.length > 1 ? (x[1] - x[0]) / 2 : 0;
  let [y0, y1] = yRange ?? [Math.min(...all), Math.max(...all)], x0 = x[0] - half, x1 = x.at(-1) + half;
  if (y0 === y1) y0 -= 1, y1 += 1;
  if (x0 === x1) x0 -= 1, x1 += 1;
  const px = (v) => LEFT + ((v - x0) / (x1 - x0)) * (W - LEFT - RIGHT), py = (v) => height - BOTTOM - ((v - y0) / (y1 - y0)) * (height - TOP - BOTTOM);
  const svg = make("svg", { viewBox: `0 0 ${W} ${height}`, role: "img", "aria-label": `${label}. ${rest}`, class: "chart" });
  for (const v of ticks(y0, y1, 3)) svg.append(make("line", { x1: LEFT, x2: W - RIGHT, y1: py(v), y2: py(v), class: "rule" }), make("text", { x: LEFT - 6, y: py(v) + 4, "text-anchor": "end" }, yText(v)));
  for (const v of ticks(x0, x1)) {
    const at = px(v);
    svg.append(make("text", { x: at, y: height - 5, "text-anchor": at > W - 24 ? "end" : at < LEFT + 12 ? "start" : "middle" }, xText(v)));
  }
  const path = (ys) => x.map((v, i) => `${px(v).toFixed(1)},${py(ys[i]).toFixed(1)}`);
  if (band) svg.append(make("polygon", { points: [...path(band[0]), ...path(band[1]).reverse()].join(" "), class: "area" }));
  if (bars) {
    const wide = Math.max(1, Math.min(24, (W - LEFT - RIGHT) / bars.length - 2));
    const draw = (list, name) => list.forEach((v, i) => { if (v > y0) svg.append(make("rect", { x: px(x[i]) - wide / 2, width: wide, y: py(v), height: py(y0) - py(v), class: name })); });
    draw(bars, part ? "column whole" : "column");
    if (part) draw(part, "column");
  }
  for (const m of marks) {
    const across = "y" in m;
    if (!across && (m.x < x0 || m.x > x1)) continue;
    svg.append(make("line", across ? { x1: LEFT, x2: W - RIGHT, y1: py(m.y), y2: py(m.y), class: "mark" } : { x1: px(m.x), x2: px(m.x), y1: TOP, y2: height - BOTTOM, class: "mark" }));
  }
  for (const l of lines) svg.append(make("polyline", { points: path(l.y).join(" "), class: l.class ?? "curve" }));
  for (const m of marks) {
    if ("y" in m) svg.append(make("text", { x: W - RIGHT, y: py(m.y) < TOP + 14 ? py(m.y) + 12 : py(m.y) - 4, "text-anchor": "end", class: "over" }, m.text));
    else if (m.x >= x0 && m.x <= x1) svg.append(make("text", { x: px(m.x) + (px(m.x) > W / 2 ? -4 : 4), y: TOP + 10, "text-anchor": px(m.x) > W / 2 ? "end" : "start", class: "over" }, m.text));
  }
  const cursor = make("line", { y1: TOP, y2: height - BOTTOM, class: "cursor", visibility: "hidden" }), text = h("p", { class: "hint read" }, rest);
  svg.append(cursor);
  svg.addEventListener("pointermove", (e) => {
    const b = svg.getBoundingClientRect(), at = x0 + ((((e.clientX - b.left) / b.width) * W - LEFT) / (W - LEFT - RIGHT)) * (x1 - x0);
    let i = 0;
    for (let k = 1; k < x.length; ++k) if (Math.abs(x[k] - at) < Math.abs(x[i] - at)) i = k;
    cursor.setAttribute("x1", px(x[i]));
    cursor.setAttribute("x2", px(x[i]));
    cursor.setAttribute("visibility", "visible");
    text.textContent = say(i);
  });
  svg.addEventListener("pointerleave", () => { cursor.setAttribute("visibility", "hidden"); text.textContent = rest; });
  return h("div", { class: "plot" }, svg, text);
}
