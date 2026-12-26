"""Streaming proof checker for program.py --proof.

Each block is checked over a Laurent polynomial ring over the integers in
formal cos(2*pi*j / 2^k) factors, with (sqrt(2))^2=2. The checker derives
the interface from the required DFT, not from the proposed operation list.
No floating point, random input, or modular evaluations are used.
"""
import argparse
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryFile
from plan import plan, MODES

cache = lru_cache(maxsize=32768)


@cache
def product(a, b):
    if not a:
        return b
    if not b:
        return a
    powers = {}
    for i, w in a + b:
        powers[i] = powers.get(i, 0) + w
    return tuple(sorted((i,w) for i,w in powers.items() if w))


@cache
def two(p):
    return ((1,p),) if p else ()


@cache
def invert(v):
    return tuple((i,-j) for i,j in v)


def equivalent(a, b):
    if a == b:
        return True
    # Signed terms can have equal powers modulo (sqrt(2))**2=2, especially
    # in the centred H4 and H8 circuits. Clear denominators per row.
    groups = {}
    for row, sign in ((a, 1), (b, -1)):
        for (i, c), v in row.items():
            p = c[0][1] if c and c[0][0] == 1 else 0
            key = i, p % 2, c[1:] if p else c
            groups.setdefault(key, []).append((v*sign, p//2))
    for terms in groups.values():
        low = min(j for _, j in terms)
        if sum(v << (j-low) for v,j in terms) != 0:
            return False
    return True


def angle(n, k):
    """First-quadrant cosine literally, reduced to primitive angle."""
    assert 0 <= 4*k < n
    if not k:
        return ()
    if 8*k == n:
        return two(-1)
    low = k & -k
    return (((n+k)//low, 1),)


@cache
def denom(n, k, h, q):
    n *= h
    d = two(2*q)
    while n > 4:
        t = k % (n//4)
        d = product(d, angle(n, t if t <= n//8 else n//4-t))
        n //= 4
    return d


class Check:
    allow_zero = False
    signed_marks = False
    order_shift = 1

    def __init__(self, f, mode):
        self.f = f
        self.mode = mode
        tag, version, n, sign = next(f).split()
        assert (tag, version, sign) == ("ABFFT", "1", "+1")
        self.n = int(n)
        assert self.n > 0 and self.n & (self.n-1) == 0
        self.wire = 2*self.n
        self.add = self.mul = self.blocks = 0
        self.constants = [None]

    def block(self, kind, source, expected):
        # Only designated inputs and new gates are readable before the cut.
        inputs = [abs(i) for pair in source for i in pair if i != 0]
        if not self.signed_marks:
            assert all(i>=0 for pair in source for i in pair)
        rows = {i: {(i, ()): 1} for i in inputs}
        assert len(rows) == len(inputs)
        if self.allow_zero:
            rows[0] = {}
        else:
            assert len(inputs) == len(source)*2
        while True:
            line = next(self.f).split()
            op = line[0]
            if op == kind:
                ids = [int(t) for t in line[1:]]
                assert len(ids) == len(expected)
                for i, want in zip(ids, expected):
                    assert (i==0) == (not want)
                    if self.signed_marks and i<0:
                        i,want = -i,{k:-v for k,v in want.items()}
                    assert equivalent(rows[i], want), (kind, self.wire, i, rows[i], want)
                self.blocks += 1
                return list(zip(ids[::2], ids[1::2]))
            if op == "C":
                c = two(int(line[1]))
                assert len(line) % 2 == 0
                for i in range(2,len(line),2):
                    k, m = int(line[i]), int(line[i+1])
                    assert 2 <= abs(m) <= self.n.bit_length()+self.order_shift
                    v = angle(1 << abs(m), k)
                    c = product(c, v if m > 0 else invert(v))
                self.constants.append(c)
                continue
            assert len(line) == 3
            i, j = int(line[1]), int(line[2])
            if op == "M":
                assert 0 < j < len(self.constants)
                c = self.constants[j]
                row = {(k, product(w,c)): v for (k,w),v in rows[i].items()}
                self.mul += 1
            else:
                assert op in ("A", "S"), op
                sign = 1 if op == "A" else -1
                row = rows[i].copy()
                for k, v in rows[j].items():
                    row[k] = row.get(k,0) + sign*v
                    if not row[k]:
                        del row[k]
                self.add += 1
            self.wire += 1
            rows[self.wire] = row

    def leaf(self, n, g, h, q, offsets, stride, w8, w4):
        # The order of the address bits follows the root-to-leaf odd choices.
        x = []
        for base in offsets:
            for j in range(n):
                pos = (base + j*stride) % self.n
                x.append((2*pos+1, 2*pos+2))
        d = g + int(n == 2)
        assert 3*w8 + 2*w4 <= d
        gap = 1
        for radix in [8]*w8 + [4]*w4 + [2]*(d-3*w8-2*w4):
            c = () if radix == 2 else two(-2)
            for base in range(0,len(x),radix*gap):
                for start in range(base,base+gap):
                    pos = [start + gap*j for j in range(radix)]
                    parts = [x[j] for j in pos]
                    rows = [{(parts[j][im], c): (-1)**((j&k).bit_count())
                             for j in range(radix)} for k in range(radix) for im in (0,1)]
                    for i, v in zip(pos, self.block("W", parts, rows)):
                        x[i] = v
            gap *= radix
        assert gap == n << g
        for i, pair in enumerate(x):
            c = product(two(2*(w8+w4)), invert(denom(n, i%n, h, q)))
            x[i] = self.block("L", [pair], [{(j,c):1} for j in pair])[0]
        return x

    def branch(self, n, offsets, stride, h, q):
        g = len(offsets).bit_length()-1
        assert len(offsets) == 1 << g
        p = plan(n.bit_length()-1, g, h, q, self.mode)
        if n <= 2:
            return self.leaf(n, g, h, q, offsets, stride, p.a, p.b)
        r = n//4
        hA = 2*h if h < 4 else 2
        A = self.branch(n//2, offsets, 2*stride, hA, p.a)
        child = [i + s*stride for i in offsets for s in (1,-1)]
        BC = self.branch(n//4, child, 4*stride, 1, p.b)
        y = [None] * (n << g)
        for k in range(r):
            # The odd contribution at k+t*r is cos(theta) B + i sin(theta) C.
            # B and C are DFTs of the sum and difference of opposite odd inputs.
            c = angle(n,k)
            s = angle(n,r-k) if k else None
            phases = ((c,s,1,1), (s,c,-1,1), (c,s,-1,-1), (s,c,1,-1))
            coef = []
            for t, (co,si,rc,rs) in enumerate(phases):
                l = k + t*r
                req = invert(denom(n, l, h, q))
                av = product(req,denom(n//2, l % (n//2), hA, p.a))
                ov = product(req,denom(n//4, k, 1, p.b))
                bv = None if co is None else product(ov,co)
                cv = None if si is None else product(ov,si)
                coef.append((av, bv, cv, rc, rs))
            for row in range(len(offsets)):
                i = row*n//2+k
                src = (A[i], A[i+r], BC[i], BC[i+r])
                rows = []
                for t,(av,bv,cv,rc,rs) in enumerate(coef):
                    for im in (0,1):
                        a = {(src[t%2][im],av): 1}
                        if bv is not None:
                            a[src[2][im],bv] = rc
                        if cv is not None:
                            a[src[3][1-im],cv] = rs if im else -rs
                        rows.append(a)
                out = self.block("T", src, rows)
                for t,v in enumerate(out):
                    y[row*n+k+t*r] = v
        return y

    def verify(self):
        out = self.branch(self.n, [0], 1, 0, 0)
        for re, im in out:
            assert next(self.f).split() == ["Y", str(re), str(im)]
        assert next(self.f, None) is None
        p = plan(self.n.bit_length()-1,mode=self.mode)
        assert (self.add, self.mul) == (p.add, p.mul)
        assert self.wire == 2*self.n + self.add + self.mul
        return self.n, self.blocks, self.add, self.mul, self.add+self.mul


def check(m, mode):
    from program import Program
    with TemporaryFile("w+", encoding="ascii") as f:
        Program(1 << m, out=f, proof=True).build(mode)
        f.seek(0)
        return Check(f,mode).verify()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This checker needs assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, nargs="*", help="powers to generate and check")
    parser.add_argument("--file", type=Path, help="verify a single annotated program")
    parser.add_argument("--mode", choices=MODES, default=MODES[-1])
    args = parser.parse_args()
    mode = MODES.index(args.mode)
    print("n,blocks,add,mul,count", flush=True)
    if args.file:
        assert not args.m
        with args.file.open(encoding="ascii") as f:
            print(*Check(f,mode).verify(),sep=",")
    else:
        for m in args.m or range(1,11):
            print(*check(m,mode),sep=",",flush=True)
