"""Emit or execute the selected DFT as scalar additions, subtractions and products.

Natural order, positive exponential, no normalization, n complex inputs.
Wire IDs start at 1, alternating real and imaginary. Each line A x y,
S x y or M x c appends one wire; C p a z ... declares the next constant
(starting at 1), (sqrt 2)^p times a product of cosines, each encoded as
a pair a,z meaning cos(2*pi*a/2^abs(z))^sign(z). Y re im selects a
natural-order output. Constants multiply *real* wires, not complex pairs.
W, L and T are optional proof boundaries listing the outputs of one block.
"""
from functools import lru_cache
from math import cos, pi, sqrt
from collections import Counter
import argparse
import sys
from plan import MODES, plan

ONE = (0, ())
HALF = (-2, ())
# Caches only affect construction time.
cache = lru_cache(maxsize=65536)


@cache
def times(a, b):
    if a == ONE:
        return b
    if b == ONE:
        return a
    coeff = Counter()
    for k, m in a[1] + b[1]:
        coeff[k, abs(m)] += 1 if m > 0 else -1
    pairs = tuple((k, m if power > 0 else -m) for (k, m), power in sorted(coeff.items())
                  for _ in range(abs(power)))
    return (a[0] + b[0], pairs)


@cache
def inverse(a):
    return -a[0], tuple((k, -m) for k, m in a[1])


@cache
def cosine(m, k):
    """cos(2*pi*k / 2^m), in the first quadrant, excluding zero."""
    if k == 0:
        return ONE
    assert 0 < 4*k < (1 << m)
    while not k & 1:
        m, k = m-1, k//2
    if m == 3:
        return -1, ()
    return 0, ((k, m),)


@cache
def scale(m, k):
    if m < 3:
        return ONE
    size = 1 << (m-2)
    k %= size
    return times(cosine(m, min(k, size-k)), scale(m-2, k))


def denominator(m, h, q, k):
    s = scale(m + h.bit_length() - 1, k) if h else ONE
    return times((2*q, ()), s)


@cache
def numerical(c):
    value = 2.0**(c[0]//2) * (sqrt(2) if c[0] % 2 else 1)
    for k, m in c[1]:
        # Avoid subtracting nearby arguments when the cosine is small.
        from math import sin
        d = 1 << abs(m)
        t = cos(2*pi*k/d) if 8*k <= d else sin(2*pi*(d//4-k)/d)
        value = value * t if m > 0 else value / t
    return value


class Program:
    def __init__(self, n, data=None, out=None, proof=False):
        self.n = n
        self.wire = 2*n
        self.add = self.mul = 0
        self.values = [None] + [v for z in data for v in (z.real, z.imag)] if data is not None else None
        self.out = out
        self.proof = proof
        self.coeff = {}
        if out is not None:
            out.write(f"ABFFT 1 {n} +1\n")

    def mark(self, kind, wires):
        if self.proof:
            self.out.write(kind+"".join(f" {a} {b}" for a, b in wires)+"\n")

    def scalar_add(self, a, b):
        # Signed references are temporary. No unary negation gates or negative
        # output references are used in the stored program.
        if a < 0 and b < 0:
            return -self.scalar_add(-a, -b)
        if a < 0:
            a, b = b, a
        if self.out is not None:
            self.out.write(f"{'A' if b > 0 else 'S'} {a} {abs(b)}\n")
        v = self.values
        if v is not None:
            v.append(v[a] + v[b] if b > 0 else v[a] - v[-b])
        self.add += 1
        self.wire += 1
        return self.wire

    def scalar_mul(self, a, c):
        if c == ONE:
            return a
        if a < 0:
            return -self.scalar_mul(-a, c)
        if self.out is not None:
            if c not in self.coeff:
                self.coeff[c] = len(self.coeff)+1
                self.out.write("C " + str(c[0]) + "".join(f" {k} {m}" for k,m in c[1]) + "\n")
            self.out.write(f"M {a} {self.coeff[c]}\n")
        if self.values is not None:
            self.values.append(self.values[a] * numerical(c))
        self.mul += 1
        self.wire += 1
        return self.wire

    def plus(self, a, b):
        return self.scalar_add(a[0], b[0]), self.scalar_add(a[1], b[1])

    def minus(self, a, b):
        return self.scalar_add(a[0], -b[0]), self.scalar_add(a[1], -b[1])

    def mult(self, a, c):
        return self.scalar_mul(a[0], c), self.scalar_mul(a[1], c)

    def walsh(self, x, w, u):
        """w copies of H8/2, u copies of H4/2, rest ordinary H2."""
        gap = 1
        add, sub = self.plus, self.minus
        while gap < len(x):
            radix = 8 if w else (4 if u else 2)
            for block in range(0, len(x), radix * gap):
                for i in range(block, block+gap):
                    end = i + radix*gap
                    z = x[i:end:gap]
                    if radix == 2:
                        y = [add(z[0], z[1]), sub(z[0], z[1])]
                    elif radix == 4:
                        m = self.mult(add(add(z[0], z[1]), sub(z[2], z[3])), HALF)
                        y = [add(m, z[3]), sub(m, z[1]), sub(m, z[2]), sub(z[0], m)]
                    else:
                        # tree8.cpp, sign mask 6, subtrees 20,40,65,105,130,150.
                        a = sub(z[4], z[2])
                        b = add(z[3], z[5])
                        c = add(z[0], z[6])
                        d = sub(z[7], z[1])
                        e = add(b, c)
                        f = add(a, d)
                        hub = self.mult(add(e, f), HALF)
                        p, q = add(hub, z[1]), sub(hub, z[0])
                        r, s = sub(p, z[4]), sub(q, z[5])
                        y0, y4 = add(p, z[2]), sub(z[3], q)
                        y = [y0, sub(c, r), sub(a, s), add(f, y4),
                             y4, sub(d, s), sub(r, b), sub(e, y0)]
                    x[i:end:gap] = y
                    self.mark("W", y)
            gap *= radix
            w -= radix == 8
            u -= radix == 4
        assert w == u == 0
        return x

    def node(self, x, m, g, h, q, mode):
        n = 1 << m
        assert len(x) == n << g
        p = plan(m, g, h, q, mode)
        a, b = p.a, p.b
        before = self.add, self.mul
        if m <= 1:
            x = self.walsh(x, a, b)
            result = []
            for i, t in enumerate(x):
                y = self.mult(t, times((2*(a+b), ()), inverse(denominator(m,h,q,i%n))))
                result.append(y)
                self.mark("L", (y,))
        else:
            r = n//4
            ax = x[::2]
            # For each copy, put x[4*j+1] before circular x[4*j-1].
            # The pair transform itself is delayed to the Walsh leaves.
            ox = []
            for i in range(0, len(x), n):
                ox.extend(x[i+1:i+n:4])
                ox.append(x[i+n-1])
                ox.extend(x[i+3:i+n-1:4])
            ev = self.node(ax, m-1, g, {0:0, 1:2, 2:4, 4:2}[h], a, mode)
            oc = self.node(ox, m-2, g+1, 1, b, mode)
            result = [None] * len(x)
            raw = 1 if h == 4 else h
            for k in range(r):
                odd = denominator(m-2, 1, b, k)
                d0 = denominator(m, raw, a, k)
                d1 = denominator(m, raw, a, k+r)
                v0 = times(odd, inverse(d0))
                v1 = times(odd, inverse(d1))
                cr = cosine(m, k)
                br, ci = times(cr, v0), times(cr, v1)
                if k:
                    sr = cosine(m, r-k)
                    bi, cs = times(sr, v1), times(sr, v0)
                post = [times((d0,d1)[j & 1], inverse(denominator(m,h,q,k+j*r))) for j in range(4)]
                for j in range(1 << g):
                    t = 2*j*r+k
                    B, C = oc[t], oc[t+r]
                    R = self.mult(B, br)
                    I = self.mult(C, ci)
                    U = (I[1], -I[0])
                    if k:
                        S = R if br == bi else self.mult(B, bi)
                        V = I if ci == cs else self.mult(C, cs)
                        T = self.plus(R, (-V[1], V[0]))
                        U = self.plus(U, S)
                    else:
                        T = R
                    y = [self.plus(ev[t], T), self.minus(ev[t+r], U),
                         self.minus(ev[t], T), self.plus(ev[t+r], U)]
                    for i, z in enumerate(y):
                        result[j*n+k+i*r] = self.mult(z, post[i])
                    if self.proof:
                        self.mark("T", [result[j*n+k+i*r] for i in range(4)])
        assert (self.add-before[0], self.mul-before[1]) == (p.add,p.mul), (
            (m,g,h,q,a,b), self.add-before[0],self.mul-before[1],p)
        return result

    def build(self, mode=4):
        assert self.n > 0 and self.n & (self.n - 1) == 0
        out = self.node([(2*i+1, 2*i+2) for i in range(self.n)],
                        self.n.bit_length()-1, 0, 0, 0, mode)
        assert all(i>0 and j>0 for i,j in out)
        if self.out is not None:
            for i, j in out:
                self.out.write(f"Y {i} {j}\n")
        if self.values is not None:
            return [complex(self.values[i], self.values[j]) for i,j in out]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, help="length 2^m")
    parser.add_argument("--mode", choices=MODES, default=MODES[-1])
    parser.add_argument("--slp", action="store_true", help="write the actual gate list on stdout")
    parser.add_argument("--proof", action="store_true", help="emit SLP with checkable boundaries")
    args = parser.parse_args()
    emit = args.slp or args.proof
    prog = Program(1 << args.m, out=sys.stdout if emit else None, proof=args.proof)
    prog.build(MODES.index(args.mode))
    print(f"n={prog.n} additions={prog.add} multiplications={prog.mul} count={prog.add + prog.mul}",
          file=sys.stderr if emit else sys.stdout)
