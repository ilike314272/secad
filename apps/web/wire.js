// Protobuf encoding for the messages in schema.js.
import { schema } from "./schema.js";

const text = new TextEncoder(), utf8 = new TextDecoder("utf-8", { fatal: true });
const WIRE = { double: 1, string: 2, bool: 0, uint32: 0 };

/** A message with every field at its default. Nested messages are present, so fields can be edited directly. */
export function create(type, values = {}) {
  const out = {};
  for (const [, name, kind, repeated] of schema[type])
    out[name] = repeated ? [] : kind === "string" ? "" : kind === "bool" ? false : kind in WIRE ? 0 : create(kind);
  for (const [name, v] of Object.entries(values)) {
    if (!(name in out)) throw new Error(`${type} has no field ${name}`);
    out[name] = v;
  }
  return out;
}

export function encode(type, message) {
  const out = [];
  let size = 0;
  const push = (bytes) => { out.push(bytes); size += bytes.length; };
  const varint = (v) => {
    const b = [];
    for (; v > 127; v = Math.floor(v / 128)) b.push((v % 128) | 128);
    b.push(v);
    push(Uint8Array.from(b));
  };
  const doubles = (list) => {
    const view = new DataView(new ArrayBuffer(list.length * 8));
    list.forEach((v, i) => view.setFloat64(i * 8, v, true));
    push(new Uint8Array(view.buffer));
  };
  for (const [number, name, kind, repeated] of schema[type]) {
    const value = message[name];
    if (repeated && kind === "double") {
      if (value.length) varint(number * 8 + 2), varint(value.length * 8), doubles(value);
      continue;
    }
    for (const v of repeated ? value : [value]) {
      if (kind === "double") {
        if (typeof v !== "number") throw new Error(`${type}.${name} is not a number`);
        if (v !== 0 || Object.is(v, -0)) varint(number * 8 + 1), doubles([v]);
      } else if (kind === "uint32") {
        if (!Number.isInteger(v) || v < 0 || v > 0xffffffff) throw new Error(`${type}.${name} is not a whole number`);
        if (v) varint(number * 8), varint(v);
      } else if (kind === "bool") {
        if (v) varint(number * 8), varint(1);
      } else {
        const bytes = kind === "string" ? text.encode(v) : encode(kind, v);
        if (bytes.length || repeated) varint(number * 8 + 2), varint(bytes.length), push(bytes);
      }
    }
  }
  const all = new Uint8Array(size);
  let at = 0;
  for (const b of out) all.set(b, at), at += b.length;
  return all;
}

export function decode(type, bytes, into = create(type)) {
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const fields = new Map(schema[type].map((f) => [f[0], f]));
  let p = 0;
  const need = (n) => { if (n > bytes.length - p) throw new Error("The file is cut short"); };
  const varint = () => {
    let v = 0, scale = 1;
    for (let i = 0; i < 10; i++) {
      need(1);
      const b = bytes[p++];
      v += (b & 127) * scale;
      scale *= 128;
      if (b < 128) return v;
    }
    throw new Error("The file is damaged");
  };
  while (p < bytes.length) {
    const tag = varint(), wire = tag % 8, field = fields.get(Math.floor(tag / 8));
    const [, name, kind, repeated] = field ?? [];
    const packed = repeated && kind === "double" && wire === 2;
    if (!field || (wire !== (WIRE[kind] ?? 2) && !packed)) {  // unknown field
      if (wire === 0) varint();
      else if (wire === 1 || wire === 5) { const n = wire === 1 ? 8 : 4; need(n); p += n; }
      else if (wire === 2) { const n = varint(); need(n); p += n; }
      else throw new Error("The file is damaged");
      continue;
    }
    if (wire === 1) {
      need(8);
      const v = view.getFloat64(p, true);
      p += 8;
      if (repeated) into[name].push(v); else into[name] = v;
    } else if (wire === 0) {
      const v = varint();
      into[name] = kind === "bool" ? v !== 0 : v % 2 ** 32;
    } else {
      const n = varint();
      need(n);
      const part = bytes.subarray(p, p + n);
      p += n;
      if (packed) {
        if (n % 8) throw new Error("The file is damaged");
        for (let i = 0; i < n; i += 8) into[name].push(view.getFloat64(p - n + i, true));
      } else if (kind === "string") { if (repeated) into[name].push(utf8.decode(part)); else into[name] = utf8.decode(part); }
      else if (repeated) into[name].push(decode(kind, part));
      else decode(kind, part, into[name]);
    }
  }
  return into;
}
