"""Plan a real-operation complex DFT. No numeric equality decisions.

m = log2(transform length), g = preceding odd choices collected for a
joint Walsh transform; h = 0,1,2,4 for the four split-radix scale patterns.
Each output of this node is divided by 2**q * s_{h*n,k}, s_{0,k}=1.

Modes, in increasing order:
jf       ordinary terminal butterflies
restore  optionally replace triples by H8/2, restore each block immediately
delay    choose the odd-branch dyadic scale
move     also choose the even scale at h=4 nodes
hybrid   include H4/2 blocks
"""
from dataclasses import dataclass
from functools import cache
import argparse
import csv
import sys

MODES = ("jf", "restore", "delay", "move", "hybrid")


@dataclass(frozen=True, order=True)
class Plan:
    count: int
    mul: int
    a: int
    b: int

    @property
    def add(self):
        return self.count - self.mul


def jf(m):
    """Johnson-Frigo, IEEE TSP 55 (2007), Eq. 1. Use integral operations."""
    if m == 0:
        return 0
    v = (102*m - 124)*(1 << m) - 54*m + (16 - 6*m)*(-1)**m + 216
    assert v % 27 == 0
    return v // 27


def local(m, h, q, a, b):
    """Real additions and multiplications for a *single* merge of length n."""
    n = 1 << m
    assert m >= 2 and (h == 4 or a == q)
    # Two real multiplies per nontrivial real coefficient times a complex value.
    products = int(a != b) + int(a != b or h == 2)  # k=0
    if n >= 8:
        # k=n/8. The two occurrences of each scaled B or C are shared.
        products += 2 * int(a != b or h in (0, 2))
        # For h=1 or h=4, one component of the rotation is exactly one
        # when a==b. We never assume any other cancellation here.
        products += (n//4 - 2) * (2 if a == b and h in (1, 4) else 4)
    if h == 4:
        products += n - int(a == q)
    return 3*n - 4, 2*products


@cache
def plan(m, g=0, h=0, q=0, mode=4):
    assert m >= 0 and g >= 0 and q >= 0 and h in (0, 1, 2, 4)
    if m <= 1:
        d = g + m
        size = 1 << d
        def leaves():
            for w in range(1 + (d//3 if mode >= 1 else 0)):
                for u in range(1 + ((d - 3*w)//2 if mode >= 4 else 0)):
                    # w=number of H8/2 layers; u=number of H4/2 layers
                    add = 2*size*d - 5*(size*w//4) - size*u//2
                    mul = size*w//4 + size*u//2
                    # For h=4, m=1, the second output needs sqrt(2)
                    # even if no dyadic correction is needed there.
                    mul += (2*size if w+u != q else size*int(m == 1 and h == 4))
                    yield Plan(add + mul, mul, w, u)
        return min(leaves())

    # The cap bounds our grammar only. It does not assert optimality.
    cap = (g + (m+1)//2) // (2 if mode >= 4 else 3)
    choices = range(cap + 1)
    def branches():
        for a in (choices if mode >= 3 and h == 4 else (q,)):
            ea = plan(m-1, g, {0: 0, 1: 2, 2: 4, 4: 2}[h], a, mode)
            for b in (choices if mode >= 2 else (q,)):
                ob = plan(m-2, g+1, 1, b, mode)
                add, mul = local(m, h, q, a, b)
                yield Plan(ea.count + ob.count + ((add + mul) << g),
                           ea.mul + ob.mul + (mul << g), a, b)
    return min(branches())


def table(max_m):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("n",) + MODES + ("hybrid_add", "hybrid_mul"))
    for m in range(1, max_m + 1):
        row = [plan(m, mode=i) for i in range(len(MODES))]
        assert row[0].count == jf(m)
        assert all(a.count >= b.count for a, b in zip(row, row[1:]))
        writer.writerow((1 << m, *(p.count for p in row), row[-1].add, row[-1].mul))


def trace(m, mode):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("path", "m", "g", "h", "q", "a_or_H8", "b_or_H4", "subtree_add", "subtree_mul"))
    def walk(m, g, h, q, name):
        p = plan(m, g, h, q, mode)
        writer.writerow((name, m, g, h, q, p.a, p.b, p.add, p.mul))
        if m >= 2:
            walk(m-1, g, {0: 0, 1: 2, 2: 4, 4: 2}[h], p.a, name+"E")
            walk(m-2, g+1, 1, p.b, name+"O")
    walk(m, 0, 0, 0, "")


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--max-m", type=int, default=24)
    args.add_argument("--trace", type=int, help="log2(n) for a single expansion")
    args.add_argument("--mode", choices=MODES, default=MODES[-1])
    ns = args.parse_args()
    if ns.trace is None:
        table(ns.max_m)
    else:
        trace(ns.trace, MODES.index(ns.mode))
