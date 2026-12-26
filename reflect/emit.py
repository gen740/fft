"""Emit signed ABFMA 3 instructions, with a reference for the exact checker."""

import io
from bridge import Generate, times, inverse
from diamond import ONE
from diamond_real import Signs
from diamond_emit import reference


class Twine(Generate):
    def __init__(self, n, rule):
        # Bridge assumes rotations end a shared region. A paired rotation
        # can continue through the next Walsh pair, which we handle below.
        internal = [z for j, z in enumerate(n.cells) if z.turn and n.down[j] >= 0]
        assert all(z.turn == 1 for z in internal)
        for z in internal:
            z.turn = 0
        try:
            super().__init__(n, rule)
        finally:
            for z in internal:
                z.turn = 1

    def emit_pair(self, d):
        n = self.g
        s = self.primary
        a, b, u, v = [n.cells[k] for k in (d.a, d.b, d.u, d.v)]
        if not a.turn:
            if u.turn and self.has(d.u):
                assert u.turn == v.turn == 1 and s[d.u] == s[d.v] == 0 and self.has(d.v)
                u.turn = v.turn = 0
                try:
                    super().emit_pair(d)
                finally:
                    u.turn = v.turn = 1
            else:
                super().emit_pair(d)
            return
        assert a.turn == b.turn == 1 and s[d.a] == s[d.b] == 0 and a.c == b.c
        assert u.tag == v.tag == "J" and s[d.u] == s[d.v]
        assert self.has(d.u) and self.has(d.v)
        eps = (-1) ** s[d.u]
        t = a.c
        x, y, w, mz = (self.get(i) for i in [a.x, a.y, b.x, b.y])
        p = self.get(u.x)
        r = self.get(v.y)
        assert p and r
        if x and mz:
            c = t
            step = self.scalar(p, eps * r, c)
            U = self.corrected(step, -eps * mz, ONE, times(t, t))
            V = self.corrected(step, -x, ONE, times(t, t))
        else:
            assert y and w
            c = inverse(t)
            step = self.scalar(p, -eps * r, c)
            U = self.corrected(step, eps * w, t, c)
            V = self.corrected(-step, y, t, c)
        self.put(d.u, s[d.u], U)
        self.put(d.v, s[d.v], V, c)
        v.c = c
        for j in n.consumers[d.v]:
            z = n.cells[j]
            assert n.pred(z.y) == d.v and n.up[j] >= 0
            z.c = times(z.c, inverse(c))


def issue(n, q):
    choices = {id(d): v for d, v in zip(n.links, q, strict=True)}
    p = Twine(n, lambda _, d: choices[id(d)])
    assert all(p.live)
    p.real = n.real
    p.size = n.base
    buf = io.StringIO()
    buf.write("ABDIAMOND 2\n")
    reference(n, buf)
    buf.write(f"ABFMA 3 {n.n} {'real' if n.real else 'complex'}\n")
    p.proof = True
    p.dest = Signs(n, buf, True) if n.real or n.extra else buf
    old = n.outputs
    if n.real:
        n.outputs = []
    p.build()
    if n.real:
        n.outputs = old
        for a, b in old:
            p.dest.write(f"Y {p.get(a)} {p.get(b)}\n")
    return buf.getvalue(), p.unity, p.fma
