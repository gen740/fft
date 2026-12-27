"""Signed, positive-exponent FFT. The two lanes stay independent until the top merge."""

from bridge import cosine, inverse, times
from diamond import ONE, D
from diamond_real import Real
from walsh.mirror import Mirror


def flat(rows):
    """Pairs of wires, skipping the absent sine term at DC and Nyquist."""
    return [u for row in rows for u in row if u is not None]


def imi(a):
    return -a[1], a[0]


def neg(a):
    return -a[0], -a[1]


class Graph(Mirror):
    def __init__(self, m):
        self.consumers = {}
        self.dc_level = {}
        super().__init__(m, True, mode=set(), early=())

    def split(self, x, n, *, paired=False):
        """One split for all merges. Emit every even child before any odd child."""
        r = n // 4
        # Each block is [4j+1] followed by [4j-1] with cyclic indexing.
        def odd(j):
            return x[j+1:j+n:4] + [x[j+n-1]] + x[j+3:j+n-1:4]

        starts = range(0, len(x), n)
        if paired:
            assert len(x) == 2*n
            return ([self.rec(x[j:j+n:2], 2*r) for j in starts],
                    [self.rec(odd(j), r) for j in starts])
        return self.rec(x[::2], 2*r), self.rec([v for j in starts for v in odd(j)], r)

    def branch(self, x, n):
        if self.m <= 3:
            return super().branch(x, n)
        m = self.m
        r = n // 4
        ev, odd = self.split(x, n)
        out = [None] * n
        ax = self.append

        def cross(a, b):
            x, y = ax(a[0], -b[1], tag="J")
            z, w = ax(a[1], b[0], tag="J")
            return (x, z), (y, w)

        bf = self.butterfly
        for k in range(r // 2 + 1):
            c = cosine(m, k)
            a, b = ev[k]
            d, e = ev[r - k]
            br, bi = odd[k]
            dr, di = odd[k + r // 2 + 1]
            if k == 0:
                out[0], out[2 * r] = bf(a, br, tag="U")
                out[r], out[3 * r] = bf(d, imi(dr), tag="V")
            else:
                z = cross(a, b)
                if 2 * k == r:
                    P = cross(br, dr)
                else:
                    g = cross(d, neg(e))
                    t = times(cosine(m, r - k), inverse(c))
                    x, y = bf(br, neg(di), t, 1, "R")
                    s, h = bf((-dr[1], dr[0]), (bi[1], -bi[0]), t, 1, "R")
                    P = bf(x, neg(h), tag="J")
                    Q = bf(y, s, tag="J")
                for j in (0, 1):
                    i = (-1) ** j
                    out[(i * k) % n], out[(i * k + 2 * r) % n] = bf(z[j], P[j], c, tag="U")
                    if 2 * k < r:
                        out[(i * (r + k)) % n], out[(i * (r + k) + 2 * r) % n] = bf(
                            g[j], Q[j], c, tag="V"
                        )
            keys = list(
                dict.fromkeys((sign * k + j * r) % n for sign in (1, -1) for j in range(4))
            )
            self.mark("TOP", [out[j] for j in keys])
        return out

    def rec(self, x, n):
        # An outer Walsh axis and n real scalar inputs per copy.
        # Complex pairs are two independent lanes throughout rec().
        if len(x) == 2 * n and n >= 16:
            return self.paired(x, n)
        if n <= 2:
            return [(t, None) for t in self.leaf(x)]
        r = n // 4
        g = len(x) // n
        m = n.bit_length() - 1
        ev, bc = self.split(x, n)
        y = [None] * ((2 * r + 1) * g)
        bf = self.butterfly
        for k in range(r // 2 + 1):
            c = cosine(m, k)
            for j in range(g):
                e = j * (r + 1)
                o = j * (r // 2 + 1) * 2
                u = ev[e + k]
                w = ev[e + r - k]
                br, bi = bc[o + k]
                dr, di = bc[o + r // 2 + 1 + k]
                b = j * (2 * r + 1)
                if k == 0:
                    a, d = bf(u[0], br, tag="U")
                    y[b], y[b + r], y[b + 2 * r] = (a, None), (w[0], dr), (d, None)
                elif 2 * k == r:
                    a, d = bf(u[0], br, c, tag="M")
                    h, v = bf(u[1], dr, c, tag="L")
                    y[b + k], y[b + r + k] = (a, h), (d, neg(v))
                else:
                    t = times(cosine(m, r - k), inverse(c))
                    pr, qr = bf(br, neg(di), t, 1, "R")
                    # The other small cases have no interior angles.
                    assert g == 1
                    qi, mpi = bf(dr, neg(bi), t, 1, "R")
                    pi = neg(mpi)
                    a, d = bf(u[0], pr, c, tag="U")
                    h, v = bf(u[1], pi, c, tag="U")
                    l, p = bf(w[0], qr, c, tag="V")
                    s, t = bf(neg(w[1]), qi, c, tag="V")
                    y[b + k], y[b + r + k], y[b + 2 * r - k], y[b + r - k] = (
                        (a, h),
                        (l, s),
                        (d, neg(v)),
                        (p, neg(t)),
                    )
                peaks = dict.fromkeys(min(k + h * r, n - k - h * r) for h in range(4))
                self.mark("K", flat(y[b + i] for i in peaks))
        assert all(y)
        return y

    def paired(self, x, n):
        m = n.bit_length() - 1
        r = n // 4
        bf = self.butterfly
        ev, odd = self.split(x, n, paired=True)
        z = []
        for (a, b), (c, d) in zip(*ev):
            A = bf(a, c, tag="J")
            B = bf(b, d, tag="J") if b else (None, None)
            z.append(list(zip(A, B)))
        self.mark("J", flat([u for u, v in z] + [v for u, v in z]))
        y = [None] * (2 * (2 * r + 1))
        for k in range(r // 2 + 1):
            c = cosine(m, k)
            (br, bi), (xr, xi) = [u[k] for u in odd]
            (dr, di), (yr, yi) = [u[k + r // 2 + 1] for u in odd]
            if not k or 2 * k == r:
                start = len(self.cells)
                pr = bf(br, xr, tag="J")
                if k == 0:
                    for cell in range(start, len(self.cells)):
                        self.dc_level[cell] = m
                pi = bf(dr, yr, tag="J")
                self.mark("D", [*pr, *pi])
            else:
                t = times(cosine(m, r - k), inverse(c))
                P, Q = bf(br, neg(di), t, 1, "R")
                S, T = bf(dr, neg(bi), t, 1, "R")
                V, U = bf(neg(yi), neg(xr), t, 1, "R")
                Z, W = bf(neg(xi), neg(yr), t, 1, "R")
                pr = bf(P, neg(U), tag="J")
                qr = bf(Q, V, tag="J")
                qi = bf(S, neg(W), tag="J")
                mpi = bf(T, Z, tag="J")
                pi = tuple(neg(v) for v in mpi)
                self.mark("D", [*pr, *pi, *qr, *qi])
            for j in (0, 1):
                b = j * (2 * r + 1)
                u, w = z[k][j], z[r - k][j]
                if not k:
                    a, d = bf(u[0], pr[j], tag="U")
                    y[b], y[b + r], y[b + 2 * r] = (a, None), (w[0], pi[j]), (d, None)
                elif 2 * k == r:
                    a, d = bf(u[0], pr[j], c, tag="M")
                    h, v = bf(u[1], pi[j], c, tag="L")
                    y[b + k], y[b + r + k] = (a, h), (d, neg(v))
                else:
                    a, d = bf(u[0], pr[j], c, tag="U")
                    h, v = bf(u[1], pi[j], c, tag="U")
                    l, p = bf(w[0], qr[j], c, tag="V")
                    s, t = bf(neg(w[1]), qi[j], c, tag="V")
                    y[b + k], y[b + r + k], y[b + 2 * r - k], y[b + r - k] = (
                        (a, h),
                        (l, s),
                        (d, neg(v)),
                        (p, neg(t)),
                    )
                peaks = dict.fromkeys(min(k + h * r, n - k - h * r) for h in range(4))
                self.mark("Y4", flat(y[b + i] for i in peaks))
        return y

    def find(self):
        super().find()
        # Omitting one edge can open *two* cheaper eight-point
        # implementations. Use incidence counts alone for this move.
        waiting = {}
        for group, (ids, _, _) in enumerate(self.special):
            live = [j for j in ids[-4:] if self.down[j] >= 0]
            if len(live) == 3:
                waiting.update((j, group) for j in live)
        skip = set()
        done = set()
        for j, d in enumerate(self.links):
            if d.a in waiting and d.b in waiting:
                a, b = waiting[d.a], waiting[d.b]
                if a != b and a not in done and b not in done:
                    done.update((a, b))
                    skip.add(j)
        if skip:
            kept = [d for j, d in enumerate(self.links) if j not in skip]
            self.links = kept
            retain(self, lambda d: True)

        for u, z in enumerate(self.cells):
            if z.tag != "J":
                continue
            a = self.pred(z.x)
            b = self.pred(z.y)
            if not self.cells[a].turn:
                continue
            assert self.cells[b].turn
            if self.port(z.x):
                continue
            assert self.port(z.y) and z.y < 0 and z.x > 0
            v = self.edges[self.wire(a, 1)][0]
            assert self.cells[v].x == self.wire(a, 1) and self.cells[v].y == self.wire(b, 0)
            assert self.down[a] == self.down[b] == self.up[u] == self.up[v] == -1
            self.down[a] = self.down[b] = self.up[u] = self.up[v] = len(self.links)
            self.links.append(D(a, b, u, v))
            self.consumers[v] = [self.edges[self.wire(v, k)][0] for k in (0, 1)]


class RealGraph(Graph):
    """A second lane of structural zeros, with no gates charged for them."""

    def __init__(self, m):
        self.consumers = {}
        self.dc_level = {}
        Real.__init__(self, m, True, True)
        self.rot = True

    def butterfly(self, x, y, c=ONE, turn=0, tag="W"):
        assert x[0] and y[0] and not (x[1] or y[1])
        a, b = self.append(x[0], y[0], c, turn, tag)
        return (a, 0), (b, 0)

    def leaf(self, x):
        return Real.branch(self, x, 1)

    note = Real.note

    def branch(self, x, n):
        result = [(a[0], b[0] if b else 0) for a, b in self.rec(x, n)]
        self.neg.update(-v for p in result for v in p if v < 0)
        if self.marks is not None:
            for k, (tag, seq) in self.marks.items():
                self.marks[k] = (
                    tag,
                    [tuple(-v if abs(v) in self.neg else v for v in p) for p in seq],
                )
        return result


def retain(n, condition):
    n.down = [-1] * len(n.cells)
    n.up = [-1] * len(n.cells)
    n.links = [d for d in n.links if condition(d)]
    for j, d in enumerate(n.links):
        n.down[d.a] = n.down[d.b] = n.up[d.u] = n.up[d.v] = j
