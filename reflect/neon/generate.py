"""Pack the frozen power-of-two Reflect short DAG into a single arm64 NEON transform."""

import argparse
import csv
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from reflect import plan

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--size", type=int, choices=[1 << m for m in range(5, 14)], default=1024
)
parser.add_argument("--oracle", type=Path)
parser.add_argument("--baseline", action="store_true")
args = parser.parse_args()
N = args.size
p = plan(N)
with (Path(__file__).resolve().parents[1] / "reference.csv").open() as f:
    record = next(
        r
        for r in csv.DictReader(f)
        if int(r["n"]) == N and r["kind"] == "complex" and r["policy"] == "short"
    )
assert p.sha256 == record["sha256"]
end = 2 * N + p.ops + 1
# Two boundary groups (8 and 14 gates), 36 gates per interior
# frequency, and two extra gates at the equal-angle frequency for N >= 64.
extra = 2 if N >= 64 else 0
root = end - (8 + 36 * (N // 8 - 1) + extra + 14)
op = dict(enumerate(p._ops, 2 * N + 1))
out = {v: 2 * i + j for i, z in enumerate(p._outputs) for j, v in enumerate(z)}

# The two real trees match up to the final complex merge. Match by signed
# edges and coefficient, not by adjacency in the scalar instruction stream.
pairs = {i: i + (1 if i % 2 else -1) for i in range(1, 2 * N + 1)}
index = {(a, b, c): w for w, (a, b, c) in op.items()}
for w, (a, b, c) in op.items():
    if w >= root:
        break
    v = index[(pairs[abs(a)] * (1 if a > 0 else -1), pairs[b], c)]
    pairs[v] = w
    pairs[w] = v
g = [(i, pairs[i]) for i in op if i < root and i < pairs[i]]
# DC, interior k=1..N/8-1 (special case at N/16), k=N/8.
# Indices are offsets in the pinned scalar schedule. Each row has two lanes.
g.extend([(root + i, root + 2 + i) for i in [0, 1, 4, 5]])
for k in range(N // 8 - 1):
    i = root + 8 + k * 36 + extra * (k >= N // 16)
    if extra and k == N // 16 - 1:
        g.extend((i + j, i + j + 3) for j in [0, 1, 2, 6, 7, 8, 12, 13, 14])
        i += extra
    else:
        g.extend(
            (i + j, i + k)
            for j, k in [
                (0, 3),
                (1, 4),
                (2, 5),
                (6, 7),
                (8, 9),
                (10, 13),
                (11, 14),
                (12, 15),
            ]
        )
    g.extend((i + j, i + j + 5) for j in [*range(16, 21), *range(26, 31)])
g.extend([(end - 14, end - 13), (end - 12, end - 11)])
g.extend((i, i + 5) for i in range(end - 10, end - 5))
idx = {w: divmod(w - 1, 2) for w in range(1, 2 * N + 1)}
idx.update({w: (i, j) for i, t in enumerate(g, N) for j, w in enumerate(t)})
assert len(g) * 2 == p.ops and len(idx) == end - 1 and set(idx) == set(range(1, end))
assert {x for x, y in g if x in out} == {w for w in out if out[w] % 2 == 0}


def bits(c):
    return struct.unpack("<Q", struct.pack("<d", c))[0]


def lower(phase=0):
    """Build virtual vector instructions, tracking the sign of each lane."""
    ins = {}
    memory = {k: ("x0", k) for k in range(N)}
    const = {}
    store = {}
    signs = {w: 1 for w in range(1, 2 * N + 1)}

    def literal(v):
        if v not in const:
            mem = -1 - len(const)
            memory[mem] = ("x3", len(const))
            const[v] = mem
        return const[v]

    def emit(name, *args):
        z = N + len(ins)
        ins[z] = (name, args)
        return z

    reg = {i: i for i in range(N)}
    shuffle = {}

    def read(a, b):
        h, l = idx[abs(a)]
        k, r = idx[abs(b)]
        if h == k and l == 0 and r == 1:
            return reg[h]
        if (a, b) not in shuffle:
            if l == 1 and r == 0:
                z = emit("ext", reg[h], reg[k])
            elif l == 0 and r == 1:
                z = emit("join", reg[h], reg[k])
            else:
                z = emit("zip2" if l else "zip1", reg[h], reg[k])
            shuffle[a, b] = z
        return shuffle[a, b]

    def flip(z, sg):
        if sg == [1, 1]:
            return z
        if sg == [-1, -1]:
            return emit("fneg", z)
        return emit("eor", z, literal(tuple((1 << 63) if a < 0 else 0 for a in sg)))

    for i, ws in enumerate(g, N):
        (a, b, c), (d, e, f) = map(op.get, ws)
        x = read(abs(a), abs(d))
        y = read(b, e)
        s = [signs[abs(v)] * (1 if v > 0 else -1) for v in (a, d)]
        t = [signs[b] * c, signs[e] * f]
        assert (abs(c) == 1) == (abs(f) == 1)
        if phase & 1 and all(v in out for v in ws) and s == [-1, -1] and abs(c) != 1:
            x = flip(x, s)
            s = [1, 1]
        if phase & 2 and i >= root // 2 and s[0] != s[1]:
            x = flip(x, s)
            s = [1, 1]
        t = [u * v for u, v in zip(t, s)]
        if abs(c) == 1:
            if t[0] != t[1]:
                y = flip(y, [1, -1])
            z = emit("fadd" if t[0] > 0 else "fsub", x, y)
        else:
            neg = t[0] < 0
            coef = literal(tuple(bits(-v if neg else v) for v in t))
            z = emit("fmls" if neg else "fmla", x, y, coef)
        reg[i] = z
        signs.update(zip(ws, s))
        if ws[0] in out:
            assert out[ws[0]] + 1 == out[ws[1]]
            store[flip(z, s)] = out[ws[0]] // 2
    assert len(store) == N and set(store.values()) == set(range(N))
    return ins, memory, store, const


def allocate(ins, memory, store, order, style=0, kill=None):
    """Spill the farthest use, favoring values already backed by memory.
    Recycle scratch after last use. For a distant second use of an
    accumulator, keep its memory copy and overwrite the vector in place.
    """
    future = defaultdict(list)
    for t in reversed(range(len(order))):
        for a in ins[order[t]][1]:
            future[a].append(t)
    regs = {}
    pool = list(range(32))
    free = []
    slots = 0
    code = []

    def release(z):
        r = regs.pop(z)
        pool.append(r)

    def alloc(z, locked):
        nonlocal slots
        if not pool:

            def score(v):
                distance = future[v][-1]
                return distance + (style if v in memory else 0)

            victim = max((v for v in regs if v not in locked), key=score)
            if victim not in memory:
                if not free:
                    free.append(slots)
                    slots += 1
                memory[victim] = ("x2", free.pop())
                code.append(("str", regs[victim], *memory[victim]))
            release(victim)
        r = pool.pop()
        regs[z] = r
        return r

    for t, z in enumerate(order):
        name, args = ins[z]
        locked = set(args)
        for a in args:
            if a not in regs:
                code.append(("ldr", alloc(a, locked), *memory[a]))
            assert future[a].pop() == t
        operands = [regs[a] for a in args]
        dead = [a for a in dict.fromkeys(reversed(args)) if not future[a]]
        if len(args) == 3 and args[0] not in dead and kill is not None:
            a = args[0]
            if future[a][-1] - t > kill:
                if a not in memory:
                    if not free:
                        free.append(slots)
                        slots += 1
                    memory[a] = ("x2", free.pop())
                    code.append(("str", regs[a], *memory[a]))
                dead.append(a)
        if name == "join" and args[0] not in dead and args[1] in dead:
            name = "joinlow"
            args = args[::-1]
            operands.reverse()
        destructive = len(args) == 3 or name.startswith("join")
        if destructive and args[0] not in dead:
            # The addend must remain live. Take a fresh destination,
            # protecting both multiplicands until the FMLA.
            r = alloc(z, locked)
            code.append(("mov", r, operands[0]))
        for v in dead:
            if not future[v] and v in memory and memory[v][0] == "x2":
                free.append(memory[v][1])
            release(v)
        if not destructive or args[0] in dead:
            r = alloc(z, locked)
        if destructive:
            assert args[0] not in dead or r == operands[0]
            operands = operands[1:]
        code.append((name, r, *operands))
        if z in store:
            code.append(("str", r, "x1", store[z]))
        if not future[z]:
            release(z)
    assert not regs and slots <= 2 * N
    return code, slots


def asm(name, code, const, split):
    lines = [
        ".text",
        ".p2align 6",
        ".globl _" + name,
        "_" + name + ":",
        "sub sp,sp,#64",
        *[f"stp d{i},d{i + 1},[sp,#{(i - 8) * 8}]" for i in range(8, 16, 2)],
        "adrp x3,L" + name + "@PAGE",
        "add x3,x3,L" + name + "@PAGEOFF",
    ]
    # LDR/STR offsets address 4096 elements. Split I/O uses 8-byte
    # elements, while interleaved data, constants and spills use 16.
    bases = {}
    for op, _, *operands in code:
        if op not in ("ldr", "str"):
            continue
        base, offset = operands
        page = offset // 4096
        if page and (base, page) not in bases:
            reg = "x" + str(9 + len(bases))
            assert int(reg[1:]) <= 17
            bases[base, page] = reg
            stride = 8 if split and base in ("x0", "x1") else 16
            lines.append(f"add {reg},{base},#{page * 4096 * stride}")
    if split:
        # Use the remaining caller-saved registers for imaginary-plane bases.
        pages = min((8 * N + 4095) // 4096, (13 - len(bases)) // 2)
        free = [5, 6, 7, 8, *range(9 + len(bases), 18)]
        for i in range(2):
            for page in range(pages):
                lines.append(
                    f"add x{free[pages * i + page]},x{i},#{8 * N + page * 4096}"
                )
    for op, r, *args in code:
        if op.startswith("join"):
            lane = int(op == "join")
            lines.append(f"mov v{r}.d[{lane}],v{args[0]}.d[{lane}]")
            continue
        if op in ("ldr", "str"):
            base, offset = args
            if split and base in ("x0", "x1"):
                i = int(base[1])
                addr = 8 * offset
                high = addr // 4096
                if high >= pages:
                    lines.append(f"add x4,x{free[pages * i]},#{high * 4096}")
                    src = "x4"
                else:
                    src = f"x{free[pages * i + high]}"
                lines.extend(
                    [
                        f"add x4,{src},#{addr % 4096}",
                        f"{op} d{r},[{bases.get((base, offset // 4096), base)},#{addr % 32768}]",
                        ("ld1" if i == 0 else "st1") + " {v" + str(r) + ".d}[1],[x4]",
                    ]
                )
                continue
            page, local = divmod(offset, 4096)
            lines.append(f"{op} q{r},[{bases.get((base, page), base)},#{local * 16}]")
        else:
            fmt = "16b" if op in ("mov", "ext", "eor") else "2d"
            lines.append(
                op
                + " "
                + ",".join(f"v{x}.{fmt}" for x in (r, *args))
                + (",#8" if op == "ext" else "")
            )
    lines.extend([f"ldp d{i},d{i + 1},[sp,#{(i - 8) * 8}]" for i in range(8, 16, 2)])
    lines.extend(
        [
            "add sp,sp,#64",
            "ret",
            ".section __TEXT,__const",
            ".p2align 6",
            "L" + name + ":",
        ]
    )
    for a, b in const:
        lines.append(f".quad {a:#x},{b:#x}")
    return "\n".join(lines) + "\n"


def trace(code, const):
    """Symbolically replay both signed lanes after register and spill allocation."""
    v = {}
    ram = {("x0", i): (2 * i + 1, 2 * i + 2) for i in range(N)}
    ram.update({("x3", i): data for i, data in enumerate(const)})
    seen = set()

    def arithmetic(x, y, coef, unit):
        key = (x, abs(y), coef if y > 0 else -coef)
        sign = 1
        if key not in index:
            key = (-x, abs(y), -key[2])
            sign = -1
        w = index[key]
        assert w not in seen and (abs(coef) == 1) == unit
        seen.add(w)
        return sign * w

    for k, r, *a in code:
        if k == "ldr":
            v[r] = ram[tuple(a)]
        elif k == "str":
            if a[0] == "x1":
                assert tuple(a) not in ram
                assert tuple(out[w] for w in v[r]) == (2 * a[1], 2 * a[1] + 1)
            ram[tuple(a)] = v[r]
        elif k == "mov":
            v[r] = v[a[0]]
        elif k == "ext":
            v[r] = v[a[0]][1], v[a[1]][0]
        elif k.startswith("join"):
            q = int(k == "join")
            v[r] = tuple(v[a[0] if j == q else r][j] for j in (0, 1))
        elif k == "fneg":
            v[r] = tuple(-x for x in v[a[0]])
        elif k == "eor":
            assert all(b in (0, 1 << 63) for b in v[a[1]])
            v[r] = tuple(-x if b else x for x, b in zip(v[a[0]], v[a[1]]))
        elif k in ("fadd", "fsub"):
            v[r] = tuple(
                arithmetic(x, y, 1 if k == "fadd" else -1, True)
                for x, y in zip(v[a[0]], v[a[1]])
            )
        else:
            assert k in ("fmla", "fmls")
            c = struct.unpack("<dd", struct.pack("<QQ", *v[a[1]]))
            v[r] = tuple(
                arithmetic(x, y, t if k == "fmla" else -t, False)
                for x, y, t in zip(v[r], v[a[0]], c)
            )
    assert seen == set(op) and sum(base == "x1" for base, _ in ram) == N


def build(baseline=False):
    ins, mem, store, const = lower(0 if baseline else 3)
    code, slots = allocate(
        ins, mem, store, list(ins), 0 if baseline else 20, None if baseline else 40
    )
    trace(code, const)
    counts = Counter(row[0] for row in code)
    assert counts["fadd"] + counts["fsub"] == p.add // 2
    assert counts["fmla"] + counts["fmls"] == p.fma // 2
    print(
        f"Verified {p.ops} gates, {N} bins, scratch vectors",
        slots,
        counts,
        file=sys.stderr,
    )
    if baseline:
        return asm(f"initial{N}", code, const, False)
    return asm(f"reflect{N}", code, const, False) + asm(
        f"reflect{N}_split", code, const, True
    )


if __name__ == "__main__":
    print(build(args.baseline), end="")
    if args.oracle:
        with args.oracle.open("w") as f:
            for a, b, c in p._ops:
                print(a, b, repr(c), file=f)
            for x, y in p._outputs:
                print(x, y, file=f)
