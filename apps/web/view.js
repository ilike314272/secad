// WebGL2 drawing of the one-line diagram. Everything is instanced: one call each for the grid, line
// segments, symbols and letters. Instances change only when the study does; panning changes one uniform.
import { BranchKind } from "./schema.js";
import { GENERATOR_RADIUS, LOAD_SIZE, TRANSFORMER_RADIUS } from "./model.js";

const CAMERA = `#version 300 es
precision highp float;
uniform vec2 center, size;  // world point in the middle; canvas size in pixels
uniform float zoom;         // pixels per grid square
vec4 place(vec2 world) { vec2 p = (world - center) * zoom / size * 2.0; return vec4(p.x, -p.y, 0, 1); }
const vec2 corner[4] = vec2[](vec2(-1, -1), vec2(1, -1), vec2(-1, 1), vec2(1, 1));
`;
const OUT = `#version 300 es
precision highp float;
out vec4 color;
`;
const PROGRAMS = {
  grid: [`${CAMERA} out vec2 world; void main() { vec2 c = corner[gl_VertexID]; gl_Position = vec4(c, 0, 1); world = center + vec2(c.x, -c.y) * size / zoom * 0.5; }`,
    `${OUT} in vec2 world; uniform float zoom; uniform vec4 ink;
     float lines(float every) { vec2 d = abs(fract(world / every - 0.5) - 0.5) * every * zoom; return 1.0 - smoothstep(0.5, 1.2, min(d.x, d.y)); }
     void main() { float a = max(lines(1.0) * smoothstep(8.0, 18.0, zoom) * 0.5, lines(5.0) * smoothstep(2.0, 5.0, zoom)); color = ink * a; }`],
  // Round-ended segments with a minimum width in pixels.
  line: [`${CAMERA} layout(location=0) in vec4 ends; layout(location=1) in vec2 width; layout(location=2) in vec4 tint;
     out vec2 at; flat out float len, radius; flat out vec4 ink;
     void main() {
       vec2 a = ends.xy * zoom, b = ends.zw * zoom, d = b - a; len = length(d); d = len > 0.0 ? d / len : vec2(1, 0);
       radius = 0.5 * max(width.x * zoom, width.y); float r = radius + 1.0; vec2 c = corner[gl_VertexID];
       at = vec2(c.x < 0.0 ? -r : len + r, c.y * r); ink = tint;
       gl_Position = place((a + d * at.x + vec2(-d.y, d.x) * at.y) / zoom);
     }`,
    `${OUT} in vec2 at; flat in float len, radius; flat in vec4 ink;
     void main() { float d = length(vec2(at.x - clamp(at.x, 0.0, len), at.y)) - radius; color = ink * clamp(0.5 - d, 0.0, 1.0); }`],
  // 0 generator, 1 load, 2 transformer, 3 solid dot, 4 rectangle
  symbol: [`${CAMERA} layout(location=0) in vec4 box; layout(location=1) in vec2 kind; layout(location=2) in vec4 tint; layout(location=3) in vec4 fill;
     out vec2 at; flat out vec2 shape, half_; flat out vec4 ink, paper;
     void main() { vec2 c = corner[gl_VertexID], pad = box.zw + 3.0 / zoom; at = c * pad; half_ = box.zw; shape = kind; ink = tint; paper = fill; gl_Position = place(box.xy + at); }`,
    `${OUT} in vec2 at; flat in vec2 shape, half_; flat in vec4 ink, paper; uniform float zoom;
     void ring(float d, float w) { float o = clamp(0.5 - d * zoom, 0.0, 1.0); color = mix(color, paper, o * paper.a); float e = clamp(0.5 + 0.5 * w - abs(d * zoom), 0.0, 1.0); color = mix(color, ink, e * ink.a); }
     void main() {
       color = vec4(0); float w = max(1.6, 0.14 * zoom); int k = int(shape.x);
       if (k == 0) { ring(length(at) - half_.x, w); float x = at.x / half_.x; float s = at.y / half_.x + 0.28 * sin(x * 5.2);
         float d = abs(s) * half_.x * zoom / sqrt(1.0 + pow(1.46 * cos(x * 5.2), 2.0)); if (abs(x) < 0.6) color = mix(color, ink, clamp(0.5 + 0.5 * w - d, 0.0, 1.0)); }
       else if (k == 1) { vec2 p = at / half_; p.y *= shape.y; float d = max(abs(p.x) * 0.9 + p.y * 0.45 - 0.45, -p.y - 1.0) * half_.x * 0.9; ring(d, w); color = mix(color, ink, 0.25 * clamp(0.5 - d * zoom, 0.0, 1.0)); }
       else if (k == 2) { vec2 o = shape.y > 0.5 ? vec2(0.5, 0) : vec2(0, 0.5); float r = half_.x * 0.62; ring(length(at - o * r * 1.25) - r, w); ring(length(at + o * r * 1.25) - r, w); }
       else if (k == 3) color = ink * clamp(0.5 - (length(at) - half_.x) * zoom, 0.0, 1.0);
       else { vec2 q = abs(at) - half_; float d = max(q.x, q.y) * zoom; color = paper * clamp(0.5 - d, 0.0, 1.0); color = mix(color, ink, clamp(1.1 - abs(d), 0.0, 1.0) * ink.a); }
     }`],
  letter: [`${CAMERA} layout(location=0) in vec4 spot; layout(location=1) in vec4 source; layout(location=2) in vec4 tint; layout(location=3) in float height;
     out vec2 uv; flat out vec4 ink; out float show;
     void main() { vec2 c = corner[gl_VertexID] * 0.5 + 0.5; uv = mix(source.xy, source.zw, c); ink = tint; show = smoothstep(5.0, 8.0, height * zoom); gl_Position = show > 0.0 ? place(spot.xy + c * spot.zw) : vec4(2, 2, 2, 1); }`,
    `${OUT} in vec2 uv; in float show; flat in vec4 ink; uniform sampler2D atlas; void main() { color = ink * texture(atlas, uv).a * show; }`],
};
const LAYOUT = { line: [[4, "FLOAT"], [2, "FLOAT"], [4, "UNSIGNED_BYTE"]], symbol: [[4, "FLOAT"], [2, "FLOAT"], [4, "UNSIGNED_BYTE"], [4, "UNSIGNED_BYTE"]], letter: [[4, "FLOAT"], [4, "FLOAT"], [4, "UNSIGNED_BYTE"], [1, "FLOAT"]] };

/** A growing list of instances; floats and packed colours share one buffer. */
class Instances {
  constructor() { this.data = new ArrayBuffer(1 << 16); this.views(); this.length = 0; this.count = 0; }
  views() { this.f = new Float32Array(this.data); this.u = new Uint32Array(this.data); }
  reset() { this.length = this.count = 0; }
  add(...values) {  // numbers are floats; {rgba} is a colour
    if ((this.length + values.length) * 4 > this.data.byteLength) {
      const old = this.u;
      this.data = new ArrayBuffer(this.data.byteLength * 2);
      this.views();
      this.u.set(old);
    }
    for (const v of values) { if (typeof v === "number") this.f[this.length] = v; else this.u[this.length] = v.rgba; this.length++; }
    this.count++;
  }
}

export class View {
  constructor(canvas, redrawOverlay) {
    this.canvas = canvas;
    this.camera = { x: 20, y: 20, zoom: 14 };
    this.lists = { line: new Instances(), symbol: new Instances(), letter: new Instances() };
    this.after = redrawOverlay;
    this.gl = canvas.getContext("webgl2", { antialias: false, alpha: false });
    if (!this.gl) throw new Error("This browser or graphics driver does not support WebGL 2.");
    this.start();
    canvas.addEventListener("webglcontextlost", (e) => { e.preventDefault(); this.lost = true; });
    canvas.addEventListener("webglcontextrestored", () => { this.lost = false; this.start(); this.rebuild?.(); });
    new ResizeObserver(() => {
      // Keep a fitted drawing fitted, but never override a view that the user chose.
      const c = this.camera, f = this.fitted;
      if (f && f.x === c.x && f.y === c.y && f.zoom === c.zoom) this.fit(f.shape); else this.draw();
    }).observe(canvas);
    matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { this.readColors(); this.rebuild?.(); });
  }
  start() {
    const gl = this.gl;
    this.programs = {};
    for (const [name, sources] of Object.entries(PROGRAMS)) {
      const program = gl.createProgram();
      sources.forEach((source, i) => {
        const shader = gl.createShader(i ? gl.FRAGMENT_SHADER : gl.VERTEX_SHADER);
        gl.shaderSource(shader, source);
        gl.compileShader(shader);
        if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error(`${name}: ${gl.getShaderInfoLog(shader)}`);
        gl.attachShader(program, shader);
      });
      gl.linkProgram(program);
      if (!gl.getProgramParameter(program, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error(`${name}: ${gl.getProgramInfoLog(program)}`);
      const uniforms = Object.fromEntries(["center", "size", "zoom", "ink", "atlas"].map((u) => [u, gl.getUniformLocation(program, u)]));
      const array = gl.createVertexArray(), buffer = gl.createBuffer();
      gl.bindVertexArray(array);
      gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
      const fields = LAYOUT[name] ?? [];
      const stride = fields.reduce((s, [n, type]) => s + (type === "FLOAT" ? n * 4 : 4), 0);
      let offset = 0;
      fields.forEach(([n, type], i) => {
        gl.enableVertexAttribArray(i);
        gl.vertexAttribPointer(i, n, gl[type], type !== "FLOAT", stride, offset);
        gl.vertexAttribDivisor(i, 1);
        offset += type === "FLOAT" ? n * 4 : 4;
      });
      this.programs[name] = { program, uniforms, array, buffer };
    }
    this.atlas = gl.createTexture();
    this.glyphs = new Map();
    this.page = Object.assign(document.createElement("canvas"), { width: 1024, height: 1024 }).getContext("2d", { willReadFrequently: true });
    this.page.font = `500 ${CELL * 0.62}px "Segoe UI", system-ui, sans-serif`;
    this.page.textBaseline = "alphabetic";
    this.readColors();
  }
  readColors() {
    const probe = document.body.appendChild(document.createElement("i")), brush = document.createElement("canvas").getContext("2d", { willReadFrequently: true });
    this.colors = {};
    for (const name of ["sheet", "grid", "ink", "soft", "accent", "low", "mid", "high", "over"]) {
      probe.style.color = `var(--${name})`;
      brush.fillStyle = getComputedStyle(probe).color;
      brush.fillRect(0, 0, 1, 1);
      this.colors[name] = [...brush.getImageData(0, 0, 1, 1).data.slice(0, 3)];
    }
    probe.remove();
  }
  /** A packed colour with premultiplied alpha, from a name or [r, g, b]. */
  color(c, alpha = 1) {
    const [r, g, b] = (typeof c === "string" ? this.colors[c] : c).map((v) => Math.round(v * alpha));
    return { rgba: (Math.round(alpha * 255) * 2 ** 24 + (b << 16) + (g << 8) + r) >>> 0 };
  }
  /** Loading from 0 to 1.2 and above: quiet ink, then amber, then red. */
  ramp(v) {
    const stops = [[0, "low"], [0.6, "mid"], [0.9, "high"], [1.15, "over"]];
    for (let i = 1; i < stops.length; i++) if (v < stops[i][0] || i === stops.length - 1) {
      const t = Math.max(0, Math.min(1, (v - stops[i - 1][0]) / (stops[i][0] - stops[i - 1][0])));
      return this.colors[stops[i - 1][1]].map((a, k) => a + (this.colors[stops[i][1]][k] - a) * t);
    }
  }
  letter(ch) {
    let g = this.glyphs.get(ch);
    if (!g) {
      const n = this.glyphs.size, columns = 1024 / CELL;
      if (n >= columns * columns) return this.letter("?");
      const x = (n % columns) * CELL, y = Math.floor(n / columns) * CELL;
      const width = Math.min(CELL - 4, this.page.measureText(ch).width);
      this.page.fillText(ch, x + 2, y + CELL * 0.7);
      g = { u: [x / 1024, y / 1024, (x + width + 4) / 1024, (y + CELL) / 1024], width };
      this.glyphs.set(ch, g);
      this.fresh = true;
    }
    return g;
  }
  /** Text with its baseline box centred vertically on y. align: -1 starts at x, 0 is centred, 1 ends at x. */
  text(string, x, y, size, color, align = 0) {
    const scale = size / (CELL * 0.62), letters = [...string].slice(0, 60).map((c) => this.letter(c));
    const total = letters.reduce((s, g) => s + g.width, 0) * scale;
    let at = x - (total * (align + 1)) / 2;
    for (const g of letters) {
      this.lists.letter.add(at - 2 * scale, y - CELL * 0.48 * scale, (g.width + 4) * scale, CELL * scale, ...g.u, color, size);
      at += g.width * scale;
    }
  }
  segment(a, b, width, pixels, color) { this.lists.line.add(a[0], a[1], b[0], b[1], width, pixels, color); }
  symbol(kind, x, y, hx, hy, turn, ink, fill) { this.lists.symbol.add(x, y, hx, hy, kind, turn, ink, fill); }

  /** Turn the study into instances. `paint(id)` gives {value, label} for a branch when results are shown. */
  build(study, shape, selection, paint, extras) {
    for (const l of Object.values(this.lists)) l.reset();
    const ink = this.color("ink"), soft = this.color("soft"), paper = this.color("sheet"), accent = this.color("accent"), halo = this.color("accent", 0.28);
    const names = { bus: new Map(study.buses.map((b) => [b.id, b])), generator: new Map(study.generators.map((g) => [g.id, g])), load: new Map(study.loads.map((l) => [l.id, l])), branch: new Map(study.branches.map((b) => [b.id, b])) };
    const path = (points, width, pixels, color) => { for (let i = 1; i < points.length; i++) this.segment(points[i - 1], points[i], width, pixels, color); };
    for (const b of shape.branches) if (selection.has(`branch:${b.id}`)) path(b.points, 0.7, 9, halo);
    for (const b of shape.buses) if (selection.has(`bus:${b.id}`)) path([[b.x - b.half, b.y], [b.x + b.half, b.y]], 1.1, 12, halo);
    for (const b of shape.branches) {
      const result = paint?.(b.id), color = result ? this.color(this.ramp(result.value)) : ink;
      path(b.points, result ? 0.12 + 0.22 * Math.min(1.5, result.value) : 0.12, result ? 1.5 + 2.5 * Math.min(1.5, result.value) : 1.5, color);
      const transformer = b.kind === BranchKind.TRANSFORMER;
      if (transformer) this.symbol(2, b.x, b.y, TRANSFORMER_RADIUS * 1.9, TRANSFORMER_RADIUS * 1.9, b.across ? 1 : 0, color, paper);
      const gap = transformer ? 1.7 : 0.5, name = names.branch.get(b.id).name;
      const [x, y, align] = b.across ? [b.x, b.y - gap - 0.35, 0] : [b.x + gap, b.y, -1];
      this.text(name, x, y - (b.across && result ? 1 : 0), 0.85, soft, align);
      if (result) this.text(result.label, x, y + (b.across ? 0 : 1.05), 0.95, color, align);
    }
    for (const u of shape.units) {
      const key = `${u.kind}:${u.id}`, item = names[u.kind].get(u.id);
      path(u.points, 0.12, 1.5, ink);
      if (selection.has(key)) this.symbol(3, u.x, u.y, 1.9, 1.9, 0, halo, halo);
      if (u.kind === "generator") this.symbol(0, u.x, u.y, GENERATOR_RADIUS, GENERATOR_RADIUS, 0, ink, paper);
      else this.symbol(1, u.x, u.y, LOAD_SIZE, LOAD_SIZE, u.up ? -1 : 1, ink, paper);
      this.text(item.name, u.x + 1.7, u.y - 0.5, 0.95, ink, -1);
      this.text(`${+(item.capacity_mw ?? item.demand_mw).toPrecision(4)} MW`, u.x + 1.7, u.y + 0.6, 0.85, soft, -1);
    }
    for (const b of shape.buses) {
      path([[b.x - b.half, b.y], [b.x + b.half, b.y]], 0.36, 3.5, ink);
      this.text(names.bus.get(b.id).name, b.x - b.half - 0.5, b.y, 1, ink, 1);
    }
    extras?.(this, { ink, accent, halo, soft, paper });
    this.upload();
    this.draw();
  }
  upload() {
    const gl = this.gl;
    for (const [name, list] of Object.entries(this.lists)) {
      gl.bindBuffer(gl.ARRAY_BUFFER, this.programs[name].buffer);
      gl.bufferData(gl.ARRAY_BUFFER, list.f.subarray(0, list.length), gl.DYNAMIC_DRAW);
    }
    if (this.fresh) {
      gl.bindTexture(gl.TEXTURE_2D, this.atlas);
      gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, this.page.canvas);
      gl.generateMipmap(gl.TEXTURE_2D);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR);
      this.fresh = false;
    }
  }
  /** Ask for one frame; nothing is drawn while nothing changes. */
  draw() { this.frame ??= requestAnimationFrame(() => { this.frame = null; this.render(); }); }
  render() {
    const gl = this.gl, ratio = devicePixelRatio || 1, { canvas, camera } = this;
    if (this.lost) return;
    const w = Math.max(1, Math.round(canvas.clientWidth * ratio)), h = Math.max(1, Math.round(canvas.clientHeight * ratio));
    if (canvas.width !== w || canvas.height !== h) canvas.width = w, canvas.height = h;
    gl.viewport(0, 0, w, h);
    gl.clearColor(...this.colors.sheet.map((v) => v / 255), 1);
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.bindTexture(gl.TEXTURE_2D, this.atlas);
    for (const name of ["grid", "line", "symbol", "letter"]) {
      const { program, uniforms, array } = this.programs[name], count = name === "grid" ? 1 : this.lists[name].count;
      if (!count) continue;
      gl.useProgram(program);
      gl.bindVertexArray(array);
      gl.uniform2f(uniforms.center, camera.x, camera.y);
      gl.uniform2f(uniforms.size, w, h);
      gl.uniform1f(uniforms.zoom, camera.zoom * ratio);
      if (uniforms.ink) gl.uniform4f(uniforms.ink, ...this.colors.grid.map((v) => v / 255), 1);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, count);
    }
    this.after?.();
  }
  toWorld(clientX, clientY) {
    const r = this.canvas.getBoundingClientRect(), c = this.camera;
    return [c.x + (clientX - r.left - r.width / 2) / c.zoom, c.y + (clientY - r.top - r.height / 2) / c.zoom];
  }
  zoomAt(clientX, clientY, factor) {
    const before = this.toWorld(clientX, clientY), c = this.camera;
    c.zoom = Math.max(0.5, Math.min(120, c.zoom * factor));
    const after = this.toWorld(clientX, clientY);
    c.x += before[0] - after[0];
    c.y += before[1] - after[1];
    this.draw();
  }
  fit(shape) {
    const xs = [], ys = [];
    for (const b of shape.buses) xs.push(b.x - b.half - 3, b.x + b.half + 1), ys.push(b.y);
    for (const u of shape.units) xs.push(u.x - 2, u.x + 5), ys.push(u.y - 1.5, u.y + 1.5);
    for (const b of shape.branches) for (const p of b.points) xs.push(p[0]), ys.push(p[1]);
    const c = this.camera;
    if (!xs.length) Object.assign(c, { x: 0, y: 0, zoom: 16 });
    else {
      // Not Math.max(...xs): large networks exceed the argument limit.
      const [x0, x1, y0, y1] = [xs.reduce((a, b) => Math.min(a, b)), xs.reduce((a, b) => Math.max(a, b)), ys.reduce((a, b) => Math.min(a, b)), ys.reduce((a, b) => Math.max(a, b))];
      c.x = (x0 + x1) / 2;
      c.y = (y0 + y1) / 2;
      c.zoom = Math.max(0.5, Math.min(26, (this.canvas.clientWidth - 40) / (x1 - x0 + 2), (this.canvas.clientHeight - 40) / (y1 - y0 + 2)));
    }
    this.fitted = { ...c, shape };
    this.draw();
  }
}
const CELL = 64;
