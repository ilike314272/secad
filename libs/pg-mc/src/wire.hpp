// Protobuf wire format for the generated messages in study.pb.hpp. Input is untrusted: every length is
// checked, and any malformed byte sets `ok` to false and ends the parse.
#pragma once
#include <stdint.h>
#include <string.h>

#include <string>
#include <vector>

namespace pb {

struct Reader {
  const uint8_t *p, *end;
  bool ok = true;

  Reader(const uint8_t *data, size_t size) : p(data), end(data + size) {}

  void fail() { ok = false; p = end; }
  uint64_t varint() {
    uint64_t v = 0;
    for (int shift = 0; shift < 64 && p < end; shift += 7) {
      const uint8_t b = *p++;
      v |= (uint64_t)(b & 127) << shift;
      if (b < 128) return v;
    }
    fail();
    return 0;
  }
  bool next(uint32_t &field, uint32_t &wire) {
    if (p >= end) return false;
    const uint64_t tag = varint();
    field = (uint32_t)(tag >> 3);
    wire = tag & 7;
    if (!ok || tag >> 32 || field == 0) { fail(); return false; }
    return true;
  }
  size_t length() {
    const uint64_t n = varint();
    if (!ok || n > (uint64_t)(end - p)) { fail(); return 0; }
    return (size_t)n;
  }
  void advance(size_t n) {
    if (n > (size_t)(end - p)) fail(); else p += n;
  }
  void skip(uint32_t wire) {
    if (wire == 0) varint();
    else if (wire == 1) advance(8);
    else if (wire == 2) advance(length());
    else if (wire == 5) advance(4);
    else fail();
  }

  void one(uint32_t wire, double &v) {
    if (wire != 1) return skip(wire);
    if (end - p < 8) return fail();
    memcpy(&v, p, 8);
    p += 8;
  }
  void one(uint32_t wire, uint32_t &v) { if (wire == 0) v = (uint32_t)varint(); else skip(wire); }
  void one(uint32_t wire, bool &v) { if (wire == 0) v = varint() != 0; else skip(wire); }
  void one(uint32_t wire, std::string &v) {
    if (wire != 2) return skip(wire);
    const size_t n = length();
    v.assign((const char *)p, n);
    p += n;
  }
  template <class T> void one(uint32_t wire, T &v) {  // repeated occurrences merge, as the format requires
    if (wire != 2) return skip(wire);
    const size_t n = length();
    Reader inner(p, n);
    v.read(inner);
    if (inner.ok) p += n; else fail();
  }
  void many(uint32_t wire, std::vector<double> &v) {
    if (wire == 2) {
      const size_t n = length();
      if (n % 8) return fail();
      const size_t old = v.size();
      v.resize(old + n / 8);
      if (n) memcpy(v.data() + old, p, n);
      p += n;
    } else {
      double x = 0;
      one(wire, x);
      if (ok && wire == 1) v.push_back(x);
    }
  }
  template <class T> void many(uint32_t wire, std::vector<T> &v) {
    if (wire != 2) return skip(wire);
    if (v.size() >= 100000) return fail();  // two bytes of input must not be able to claim much memory
    v.emplace_back();
    one(wire, v.back());
  }
};

struct Writer {
  std::string out;

  void varint(uint64_t v) {
    for (; v > 127; v >>= 7) out.push_back((char)(v | 128));
    out.push_back((char)v);
  }
  void tag(uint32_t field, uint32_t wire) { varint((uint64_t)field << 3 | wire); }
  void one(uint32_t field, double v) {
    uint64_t bits;
    memcpy(&bits, &v, 8);
    if (!bits) return;  // proto3 leaves out defaults; -0.0 is not one
    tag(field, 1);
    out.append((const char *)&v, 8);
  }
  void one(uint32_t field, uint32_t v) { if (v) tag(field, 0), varint(v); }
  void one(uint32_t field, bool v) { if (v) tag(field, 0), varint(1); }
  void one(uint32_t field, const std::string &v) { if (!v.empty()) item(field, v); }
  template <class T> void one(uint32_t field, const T &v) { one(field, bytes(v)); }  // an empty message is the same as none
  void many(uint32_t field, const std::vector<double> &v) {
    if (v.empty()) return;
    tag(field, 2);
    varint(v.size() * 8);
    out.append((const char *)v.data(), v.size() * 8);
  }
  template <class T> void many(uint32_t field, const std::vector<T> &v) {
    for (const T &x : v) item(field, bytes(x));  // in a list, empty ones count
  }

 private:
  static const std::string &bytes(const std::string &v) { return v; }
  template <class T> static std::string bytes(const T &v) { Writer inner; v.write(inner); return std::move(inner.out); }
  void item(uint32_t field, const std::string &v) { tag(field, 2); varint(v.size()); out += v; }
};

}  // namespace pb
