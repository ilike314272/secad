// Decode and encode each study given as a line of base64; used by test_codec.py.
import { createInterface } from "node:readline";
import { decode, encode } from "../apps/web/wire.js";
for await (const line of createInterface({ input: process.stdin }))
  console.log(Buffer.from(encode("Study", decode("Study", new Uint8Array(Buffer.from(line, "base64"))))).toString("base64"));
