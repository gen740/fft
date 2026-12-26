"""Frozen orientation tables and exact compatibility checks for shared intermediates."""

from bridge import kind, phase
from .graph import retain


def orientation(n, d):
    # Little-endian bits of the learned local observation. The two tables
    # are the complete truth tables of the trained 4- and 5-input BNNs.
    a, b, u, v = (n.cells[i] for i in (d.a, d.b, d.u, d.v))
    pred = n.pred(a.x)
    via = pred >= 0 and n.cells[pred].tag == "J"
    if n.real:
        j = n.up[d.b]
        k = n.down[d.v]
        fields = (
            via,
            n.port(u.y),
            k >= 0 and bool(n.cells[n.links[k].u].turn),
            j >= 0 and n.links[j].v == d.b,
        )
        table = 769
    else:
        j = n.down[d.v]
        negative = j >= 0 and n.cells[n.links[j].u].y < 0
        fields = (
            via,
            negative,
            b.tag == "E",
            n.pred(v.y) >= 0 and n.port(v.y),
            n.pred(b.x) >= 0 and n.port(b.x),
        )
        table = 385876224
    return table >> sum(int(b) << i for i, b in enumerate(fields)) & 1


def condition(n, cells, rhs):
    links = []
    for i in cells:
        j = n.down[i]
        assert j >= 0
        link = n.links[j]
        rhs ^= phase(n, link)[link.b == i]
        links.append(j)
    return rhs, links


def constraints(n):
    for d in n.links:
        if min(n.up[d.a], n.up[d.b]) < 0:
            continue
        a, b, u, v = (n.cells[i] for i in (d.a, d.b, d.u, d.v))
        rhs = n.port(a.x) ^ n.port(b.x) ^ int(u.x * u.y * v.x * v.y < 0)
        cells = [n.pred(a.x), n.pred(b.x)]
        if u.turn:
            rhs ^= int(u.turn != v.turn)
        elif min(n.down[d.u], n.down[d.v]) < 0:
            continue
        else:
            cells.extend((d.u, d.v))
        yield condition(n, cells, rhs)
    for _, _, tails in n.eight.values():
        if n.cells[n.links[n.down[tails[0]]].u].tag not in ("M", "L"):
            continue
        rhs = 1
        cells = []
        for k in tails:
            w = n.cells[k].x
            rhs ^= n.port(w)
            cells.append(n.pred(w))
        yield condition(n, cells, rhs)
    for j, d in enumerate(n.links):
        if kind(n, d) == "RRJJ":
            yield 0, [j]
            yield condition(n, [d.u, d.v], 0)


def solve(n, seed):
    """Sparse elimination keeps the learned choices on all free variables."""
    base = {}
    for r, t in constraints(n):
        mask = set()
        for i in t:
            mask ^= {i}
        while mask:
            v = max(mask)
            mask.remove(v)
            if v not in base:
                base[v] = mask, r
                break
            a, b = base[v]
            mask ^= a
            r ^= b
        else:
            if r:
                raise ValueError("incompatible butterfly orientations")
    q = seed[:]
    for i, (mask, r) in sorted(base.items()):
        q[i] = (sum(q[j] for j in mask) & 1) ^ r
    return q


def drop(n, q, exclude):
    keep = {id(d) for d in n.links if not exclude(d)}
    if len(keep) == len(n.links):
        return q
    q = [v for v, d in zip(q, n.links, strict=True) if id(d) in keep]
    retain(n, lambda d: id(d) in keep)
    n.trees(True)
    return q


def schedule(n, policy):
    q = [orientation(n, d) for d in n.links]
    if not n.real and policy != "short":
        # Four-way Walsh transforms. Respect the eight-way substitutions.
        mask = 15 if policy == "flops" else 1 if n.m in (5, 7) else 3

        def direct(d):
            if kind(n, d) != "WWWW" or any(
                i in n.skip or i in n.eight for i in (d.a, d.b, d.u, d.v)
            ):
                return False
            pair = "".join(
                "-" if n.down[i] < 0 else n.cells[n.links[n.down[i]].u].tag for i in (d.u, d.v)
            )
            return mask >> ("--", "UR", "UM", "UL").index(pair) & 1

        q = drop(n, q, direct)
    # The learned one-pass repair flips the third orientation when a
    # four-variable equation fails. Check *all* equations afterwards.
    for r, t in constraints(n):
        if len(t) == 4 and sum(q[i] for i in t) % 2 != r:
            q[t[2]] ^= 1
    if any(sum(q[i] for i in t) % 2 != r for r, t in constraints(n)):
        q = solve(n, q)
    if policy == "guard":

        def small(d):
            a = n.cells[d.a]
            if not a.turn:
                return False
            p, ((k, neg), (l, m)) = a.c
            assert not p and neg == -m and k + l == 1 << (m - 2) and k < l
            return 50 * k < 1 << m

        q = solve(n, drop(n, q, small))
    assert all(sum(q[i] for i in t) % 2 == r for r, t in constraints(n))
    return q
