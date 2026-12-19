"""Run the assembly of lanes_x86.S in a small interpreter, so that the AVX-512 routines are tested on computers without AVX-512.

Every routine runs on the same random inputs in its AVX2 and AVX-512 form. Both must leave the same memory, restore the
registers they have to, and stay inside their buffers. pgm_test checks the AVX2 form against the compiled kernels on the real CPU.

    python libs/pg-math/tests/check_avx512_asm.py [object file]      # assembles lanes_x86.S with clang if none is given
"""
import math
import pathlib
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile

M64 = (1 << 64) - 1
HERE = pathlib.Path(__file__).resolve().parent


def disassemble(obj):
    tool = shutil.which("llvm-objdump") or shutil.which("objdump")
    if not tool:
        print("skipped: needs llvm-objdump or objdump")
        sys.exit(0)
    args = ["--x86-asm-syntax=intel"] if "llvm" in tool else ["-M", "intel"]
    text = subprocess.run([tool, "-d", "--no-show-raw-insn", *args, str(obj)], capture_output=True, text=True, check=True).stdout
    code, entry = [], {}
    for line in text.splitlines():
        if m := re.match(r"^[0-9a-f]+ <(\S+)>:", line):
            name = m[1]
        elif m := re.match(r"^\s*([0-9a-f]+):\s+(\S+)\s*([^#<]*)", line):
            if name not in entry:
                entry[name] = len(code)
            code.append((int(m[1], 16), m[2], [x.strip() for x in re.split(r",\s*", m[3].strip().lower()) if x]))
    return code, entry


PARTS = {}
for _i, _r in enumerate(("ax", "bx", "cx", "dx", "si", "di", "bp", "sp")):
    PARTS["r" + _r], PARTS["e" + _r] = ("r" + _r, 64), ("r" + _r, 32)
for _i in range(8, 16):
    PARTS[f"r{_i}"], PARTS[f"r{_i}d"] = (f"r{_i}", 64), (f"r{_i}", 32)
WIDTH = {"xmm": 2, "ymm": 4, "zmm": 8}


def f2i(x): return struct.unpack("<Q", struct.pack("<d", x))[0]
def i2f(x): return struct.unpack("<d", struct.pack("<Q", x))[0]
def signed(x, bits): return x - (1 << bits) if x >> (bits - 1) & 1 else x


class Machine:
    def __init__(self, code):
        self.code, self.at = code, {c[0]: i for i, c in enumerate(code)}
        self.r = {v[0]: 0x1111111111111111 for v in PARTS.values()}
        self.v = {i: [0x7FF8DEADBEEF0000] * 8 for i in range(32)}  # garbage that would spoil any result it reaches
        self.mem, self.top = {}, 0x10000
        self.flags = (0, 0)
        self.ran = set()

    def place(self, kind, values):
        """Put values in memory as a buffer of its own, with unmapped space around it."""
        data = struct.pack(f"<{len(values)}{kind}", *values)
        base = self.top
        for i, b in enumerate(data):
            self.mem[base + i] = b
        self.top += len(data) + 4096 & ~63
        return base

    def read(self, a, n): return int.from_bytes(bytes(self.mem[a + i] for i in range(n)), "little")  # KeyError: outside every buffer
    def write(self, a, x, n):
        for i, b in enumerate(x.to_bytes(n, "little")):
            if a + i not in self.mem:
                raise KeyError(hex(a + i))
            self.mem[a + i] = b

    def address(self, op, after):
        total = 0
        for sign, term in re.findall(r"([+-]?)\s*([^+\-\s]+)", re.search(r"\[(.*)\]", op)[1]):
            reg, _, k = term.partition("*")
            if reg == "rip":
                x = after - self.code_shift
            elif reg in PARTS:
                x = self.r[reg] * int(k or 1)
            elif k in PARTS:
                x = self.r[k] * int(reg)
            else:
                x = int(term, 0)
            total += -x if sign == "-" else x
        return total & M64

    def get(self, op, after, n=8):
        if op in PARTS:
            reg, bits = PARTS[op]
            return self.r[reg] & ((1 << bits) - 1)
        if "[" in op:
            return self.read(self.address(op, after), 4 if op.startswith("dword") else n)
        return int(op, 0) & M64

    def put(self, op, x):
        reg, bits = PARTS[op]
        self.r[reg] = x & ((1 << bits) - 1)

    def vec(self, op, w, after):
        if m := re.fullmatch(r"([xyz]mm)(\d+)", op):
            return self.v[int(m[2])][:w]
        a = self.address(op, after)
        if "{1to" in op or "bcst" in op:  # as LLVM and GNU write a broadcast
            return [self.read(a, 8)] * w
        return [self.read(a + 8 * i, 8) for i in range(w)]

    def setv(self, op, x):
        self.v[int(re.fullmatch(r"[xyz]mm(\d+)", op)[1])] = list(x) + [0] * (8 - len(x))

    def call(self, start, args, floats=()):
        order = ("rdi", "rsi", "rdx", "rcx", "r8", "r9")
        for reg, x in zip(order, args):
            self.r[reg] = x & M64
        for i, x in enumerate(floats):
            self.v[i][0] = f2i(x)
        self.stack = stack = self.place("Q", [0] * 512)
        self.r["rsp"] = stack + 2048 + 8  # 8 from a multiple of 16, as after any call
        self.write(stack + 2056, 0xDEAD, 8)
        for i, x in enumerate(args[6:]):
            self.write(stack + 2064 + 8 * i, x, 8)
        keep = {k: self.r[k] for k in ("rbx", "rbp", "r12", "r13", "r14", "r15", "rsp")}
        pc = start
        for _ in range(2_000_000):
            addr, name, ops = self.code[pc]
            after = self.code[pc + 1][0] if pc + 1 < len(self.code) else addr + 1
            self.ran.add(name)
            if name == "ret" or name == "retq":
                if any(self.r[k] != v for k, v in keep.items()):
                    raise AssertionError("a saved register changed")
                return
            pc = self.step(name, ops, after, pc)
        raise AssertionError("does not end")

    def step(self, name, ops, after, pc):
        g = lambda i, n=8: self.get(ops[i], after, n)
        if name[0] == "j":
            s = signed(*self.flags) if self.flags[1] else 0
            take = {"jmp": True, "jne": s != 0, "je": s == 0, "jl": self.less, "jge": not self.less, "jle": self.less or s == 0, "jg": not (self.less or s == 0)}[name]
            return self.at[int(ops[0], 16)] if take else pc + 1
        if name in ("nop", "nopw", "nopl", "vzeroupper", "data16", "cs", "int3") or (name == "xchg" and ops == ["ax", "ax"]):  # xchg ax,ax is how GNU objdump writes a no-op
            return pc + 1
        if name == "push":
            self.r["rsp"] -= 8
            self.write(self.r["rsp"], g(0), 8)
        elif name == "pop":
            self.put(ops[0], self.read(self.r["rsp"], 8))
            self.r["rsp"] += 8
        elif name in ("mov", "movabs"):
            bits = PARTS[ops[0]][1]
            self.put(ops[0], g(1, bits // 8))
        elif name == "movsxd":
            self.put(ops[0], signed(g(1, 4) & 0xFFFFFFFF, 32))
        elif name == "lea":
            self.put(ops[0], self.address(ops[1], after))
        elif name == "shl":
            self.put(ops[0], g(0) << (g(1) if len(ops) > 1 else 1))
        elif name == "imul":
            self.put(ops[0], g(0) * g(1))
        elif name == "and":
            self.put(ops[0], g(0) & g(1))
        elif name in ("add", "sub", "cmp", "inc", "dec", "test"):
            a, bits = g(0), PARTS[ops[0]][1]
            b = 1 if name in ("inc", "dec") else signed(g(1) & ((1 << bits) - 1), bits)
            a = signed(a, bits)
            exact = a & b if name == "test" else a + b if name in ("add", "inc") else a - b
            self.less = exact < 0
            self.flags = (exact & ((1 << bits) - 1), bits)
            if name not in ("cmp", "test"):
                self.put(ops[0], exact)
        else:
            self.vector(name, ops, after)
        return pc + 1

    def vector(self, name, ops, after):
        size = next((WIDTH[m[1]] for o in ops if (m := re.match(r"([xyz]mm)\d", o))), 0)
        v = lambda i: self.vec(ops[i], size, after)
        fp = lambda f, *x: [f2i(f(*map(i2f, t))) for t in zip(*x)]
        if name in ("vmovupd", "vmovdqu", "vmovdqu64", "vmovdqa", "vmovdqa64", "vmovups", "vmovapd"):
            if "[" in ops[0]:
                a = self.address(ops[0], after)
                for i, x in enumerate(v(1)):
                    self.write(a + 8 * i, x, 8)
                return
            out = v(1)
        elif name in ("vbroadcastsd", "vpbroadcastq"):
            out = [self.read(self.address(ops[1], after), 8) if "[" in ops[1] else self.vec(ops[1], 1, after)[0]] * size
        elif name == "vmovq":
            out = [self.get(ops[1], after), 0]
        elif name in ("vfmadd231pd", "vfnmadd231pd"):
            s = -1 if name[2] == "n" else 1
            out = fp(lambda a, b, c: math.fma(s * b, c, a), v(0), v(1), v(2))
        elif name == "vfmadd213pd":
            out = fp(lambda a, b, c: math.fma(b, a, c), v(0), v(1), v(2))
        elif name in ("vaddpd", "vsubpd", "vmulpd"):
            out = fp({"vaddpd": lambda a, b: a + b, "vsubpd": lambda a, b: a - b, "vmulpd": lambda a, b: a * b}[name], v(1), v(2))
        elif name in ("vxorps", "vxorpd", "vpxor", "vpxorq"):
            out = [a ^ b for a, b in zip(v(1), v(2))]
        elif name == "vpaddq":
            out = [a + b & M64 for a, b in zip(v(1), v(2))]
        elif name == "vpmuludq":
            out = [(a & 0xFFFFFFFF) * (b & 0xFFFFFFFF) for a, b in zip(v(1), v(2))]
        elif name in ("vpsrlq", "vpsllq"):
            k = int(ops[2], 0)
            out = [a >> k if name == "vpsrlq" else a << k & M64 for a in v(1)]
        elif name == "vpshufd":  # both halves from the upper one, the only form in use
            if int(ops[2], 0) != 0xF5:
                raise NotImplementedError(f"{name} {ops}")
            out = [(a >> 32) * 0x100000001 for a in v(1)]
        elif name in ("vpternlogq", "vpternlogd"):
            f = int(ops[3], 0)
            pick = lambda a, b, c: sum((f >> ((a >> i & 1) << 2 | (b >> i & 1) << 1 | c >> i & 1) & 1) << i for i in range(64))
            out = [pick(*t) for t in zip(v(0), v(1), v(2))]
        elif name == "vpblendd":
            k = int(ops[3], 0)
            mask = [sum((0xFFFFFFFF << 32 * j) for j in range(2) if k >> (2 * i + j) & 1) for i in range(size)]
            out = [a & ~m | b & m for a, b, m in zip(v(1), v(2), mask)]
        else:
            raise NotImplementedError(f"{name} {ops}")
        self.setv(ops[0], out)


def cases(name, rnd, size):
    """Arguments of one routine: a function that places them in a machine and returns (integers, floats)."""
    u = lambda n: [rnd.uniform(-1, 1) for _ in range(n)]
    lp, li = [0], []
    for i in range(size):
        li += [64 * j for j in range(i + 1, size, 1 + i % 3)]
        lp.append(len(li))
    lx, x, w, rhs = u(8 * len(li)), u(8 * size), u(8 * size), u(8)
    ui = list(range(0, size, 2))
    idx, val = [rnd.randrange(size) for _ in range(size)], u(size)
    wide, small, words = u(size * 40), u(size), [rnd.getrandbits(32) for _ in range(20)]
    big = u(120)

    def tri(m):
        return m.place("Q", [m.place("q", lp), m.place("i", li), m.place("d", lx)])
    return {
        "lu8_eliminate": lambda m: ([m.place("i", ui), len(ui), m.place("d", x), m.place("d", w), m.place("d", rhs), tri(m)], ()),
        "lu8_back": lambda m: ([size, tri(m), m.place("d", w)], ()),
        "sparse32": lambda m: ([size, m.place("i", idx), m.place("d", val), m.place("d", wide), 40, m.place("d", big[:32])], (0.7,)),
        "swing8": lambda m: ([size, m.place("d", val), m.place("d", small), m.place("d", wide), m.place("d", wide[::-1]), 320, m.place("d", u(16))], ()),
        "rk8": lambda m: ([3, min(size, 7), m.place("d", big[:7]), m.place("Q", [m.place("d", big[j:j + 40]) for j in range(7)]), 64,
                           m.place("Q", [m.place("d", big[40:64]), m.place("d", big[64:88]), m.place("d", big[88:112])])], ()),
        "philox": lambda m: ([size, (1 << 35) - 12, m.place("Q", words), m.place("Q", [0] * 16 * size), 7, 4000000000], ()),
    }[name]


def main():
    if not hasattr(math, "fma"):
        print("skipped: needs Python 3.13 for math.fma")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        obj = sys.argv[1] if len(sys.argv) > 1 else str(pathlib.Path(tmp, "lanes.o"))
        if len(sys.argv) < 2:
            subprocess.run(["clang", "-c", str(HERE.parent / "src/lanes_x86.S"), "-o", obj], check=True)
        code, entry = disassemble(obj)
    ran, count = set(), 0
    for name in ("lu8_eliminate", "lu8_back", "sparse32", "swing8", "rk8", "philox"):
        for size in (1, 2, 3, 4, 5, 8, 13):
            results = []
            for isa in ("avx2", "avx512"):
                rnd = random.Random(size)
                m = Machine(code)
                # The counter table lies in the code section; objdump shows it as instructions, so place it by hand.
                m.code_shift = 0
                base = counter_table(code, entry, isa) if name == "philox" else None
                if base is not None:
                    for i in range(8):
                        for j, b in enumerate(i.to_bytes(8, "little")):
                            m.mem[base + 8 * i + j] = b
                ints, floats = cases(name, rnd, size)(m)
                m.call(entry[f"pgm_{name}_{isa}"], ints, floats)
                ran |= m.ran
                results.append({a: b for a, b in m.mem.items() if 0x10000 <= a < m.stack})
            if results[0] != results[1]:
                print(f"FAIL {name} size {size}: AVX-512 differs from AVX2")
                return 1
            count += 1
    print(f"{count} runs: AVX-512 and AVX2 assembly agree ({len(ran)} different instructions)")
    return 0


def counter_table(code, entry, isa):
    """Address that the routine's rip-relative load of the counters 0..7 refers to."""
    i, found = entry[f"pgm_philox_{isa}"], []
    while "ret" not in code[i][1]:
        for op in code[i][2]:
            if "rip" in op:
                d = re.search(r"rip\s*([+-])\s*(\w+)", op)
                found.append((code[i + 1][0] + (int(d[2], 0) if d[1] == "+" else -int(d[2], 0))) & M64)
        i += 1
    return min(found)


if __name__ == "__main__":
    sys.exit(main())
