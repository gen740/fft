"""Symbolic checks for SHORT-PROOF.md. Standard library only."""
from collections import Counter
from itertools import product

# Linear forms over the Laurent polynomials Z[t, t^-1].
# Each key denotes an input coordinate times an integer power of t.
class Form(dict):
    def __add__(self, other):
        out = Counter(self)
        out.update(other)
        return Form((k, v) for k, v in out.items() if v)

    def __rmul__(self, scale):
        return Form((k, scale * v) for k, v in self.items() if scale * v)

    def __sub__(self, other):
        return self + (-1) * other

    def shift(self, exponent):
        return Form(((name, k + exponent), v) for (name, k), v in self.items())


def inputs(names):
    return [Form({(name, 0): 1}) for name in names.split()]


def children():
    ud, vd, ug, vg = inputs('ud vd ug vg')
    d0, d1, g0, g1 = ud + vd, ud - vd, ug + vg, ug - vg
    s = d0 + g1
    b0, b1 = s + 2 * vg, s - 2 * vd
    assert (b0, b1) == (d0 + g0, d1 + g1)
    assert 2 * d0 - b0 == d0 - g0
    assert b1 - 2 * g1 == d1 - g1


def rotation(eps, eta):
    dr, di, gr, gi = inputs('dr di gr gi')
    a, b, c, d = dr + gr, di + gi, dr - gr, di - gi
    x, y = (gr, gi) if eps == 1 else (dr, di)
    assert (c, d) == (eps * (a - 2 * x), eps * (b - 2 * y))

    z = eta * a - eps * b.shift(1)
    p = z + (2 * eps) * y.shift(1)
    q = eps * z - (2 * eta * eps) * x
    u = p - eta * (a + a.shift(2))
    v = q + (b.shift(1) + b.shift(-1))

    # Compare (Re P, Im P, Re Q, Im Q) divided by h.
    if eta == 1:
        actual = p, v.shift(1), u.shift(-1), q
        alpha, beta = 0, 1
    else:
        actual = u.shift(-1), (-1) * q, p, (-1) * v.shift(1)
        alpha, beta = 1, 0
    target = (a.shift(alpha) - d.shift(beta), b.shift(alpha) + c.shift(beta),
              (-1) * a.shift(beta) - d.shift(alpha), c.shift(alpha) - b.shift(beta))
    assert actual == target


def carrier():
    ud, vd, ug, vg = inputs('ud vd ug vg')
    d, g = ud + vd, ug - vg
    for sigma in (-1, 1):
        rd, rg = (2 * ud, 2 * ug) if sigma < 0 else ((-2) * vd, 2 * vg)
        assert sigma * d + rd == ud - vd
        assert sigma * g + rg == ug + vg
        s = d + sigma * g
        assert s + rg == d + ug + vg
        assert sigma * s + rd == ud - vd + g


def equal_angle(delta):
    # Treat hp, hq, ha and hb as independent. The identities then apply
    # in particular to the values obtained by the rotation at t=1.
    u, v, hp, hq, ha, hb = inputs('U V hp hq ha hb')
    e0, e1 = u + v, u - v
    w = e1 + delta * hp
    yp, yq = w + 2 * v, w - (2 * delta) * ha
    real = yp, yq, yp - (2 * delta) * hp, 2 * e1 - yq
    w = e0 + delta * hq
    yp, yq = w + (2 * delta) * hb, w - 2 * v
    imag = yp, yq, 2 * e0 - yp, yq - (2 * delta) * hq
    for actual, p, q in ((real, hp, hp - 2 * ha), (imag, hq + 2 * hb, hq)):
        assert actual == (e0 + delta * p, e1 + delta * q,
                          e0 - delta * p, e1 - delta * q)


def bases():
    # This optional check uses the repository's generator and exact checker.
    from io import StringIO
    import check
    import cyclotomic
    from rules import Generate, Mirror, orientation, route
    from run import executable

    for m, cost, adds in ((4, 127, 53), (5, 323, 105)):
        n = 1 << m
        for keep in (0, 1):
            early, mode = route(m)
            network = Mirror(m, True, mode=mode, early=early)
            proof = StringIO()
            emit = Generate(network, orientation, proof, True)
            for row in network.outputs:
                for wire in row:
                    emit.primary[network.pred(wire)] = keep
            emit.build()
            proof.seek(0)
            assert check.check(proof)[5:8] == (adds, cost-adds, cost)
            # Verify both versions against the Fourier matrix, independently
            # of the decomposition used by the local proof checker.
            proof.seek(0)
            row = cyclotomic.check(executable(proof))
            assert row[:4] == (n, cost, cost-adds, 2*cost-adds)
            assert row[-1] == 4*n*n
            ring = cyclotomic.Ring(n)
            coeff = [ring.one]
            unit = (ring.one, ring.neg(ring.one))
            proof.seek(0)
            gates, outputs = [None] * (2 * n + 1), []
            used = set()
            for line in executable(proof):
                tag, *args = line.split()
                if tag == 'C':
                    coeff.append(ring.constant(*map(int,args)))
                elif tag == 'D':
                    coeff.append(ring.add(*(coeff[int(a)] for a in args)))
                elif tag == 'F':
                    x, y, c = map(int, args)
                    assert coeff[c] not in (ring.zero, unit[1])
                    used.update((abs(x), abs(y)))
                    gates.append((x, y, c))
                elif tag == 'Y':
                    outputs.append(tuple(map(int, args)))
            assert len(gates) == 2 * n + 1 + cost
            assert len(outputs) == n
            final = {i for pair in outputs for i in pair}
            assert len(final) == 2 * n
            for j, lane in product(range(n // 2), (0, 1)):
                a, b = (outputs[j + k * (n // 2)][lane] for k in (keep, 1 - keep))
                assert b not in used
                x, y, c = gates[a]
                u, v, d = gates[b]
                assert abs(x) not in final and abs(y) not in final and abs(v) not in final
                # Only the two zero-angle pairs use unit coefficients.
                # At every ordinary pair also check that the doubled
                # correction used at the next merge is nonunit.
                assert (coeff[d] in unit) == (j in (0, n // 4))
                if j in (n // 8, 3 * n // 8):
                    sigma = 1 if lane == int(j == 3 * n // 8) else -1
                    assert u == sigma * a
                else:
                    assert (u, v, d) == (x, -y, c)
                    assert a not in used
                    assert ring.add(coeff[c], coeff[c]) not in unit
    print('Both signs at 16 and 32 pass exact Fourier-matrix, cost and final-pair checks.')


def counts():
    cost = [0, 4, 16]
    for m in range(3, 65):
        n, r = 1 << m, 1 << (m - 2)
        increment = (3 - 2) * r + 2 + 5 * (r - 1) + 8 * r
        assert increment == 7 * n // 2 - 3
        cost.append(cost[-1] + 2 * cost[-2] + increment)
        assert 18 * cost[-1] == (42 * m - 19) * n + 27 + (-1)**m
    refined = [0, 4, 16, 47, 127, 323]
    for m in range(6, 65):
        n = 1 << m
        increment = (cost[m] - cost[m - 1] - 2 * cost[m - 2]) + 2 * (1 - 2)
        assert increment == 7 * n // 2 - 5
        refined.append(refined[-1] + 2 * refined[-2] + increment)
        assert 144 * refined[-1] == (336 * m - 233) * n + 360 + 152 * (-1)**m
    adds = [0, 4, 16, 29, 53, 105]
    for m in range(4, 65):
        n = 1 << m
        if m >= 6:
            adds.append(adds[-1] + 2 * adds[-2] + n // 4 - 1)
        flops = 2 * refined[m] - adds[m]
        assert 48 * flops == (216 * m - 275) * n + 216 + 8 * (-1)**m
    return cost, refined


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    children()
    for eps, eta in product((-1, 1), repeat=2):
        rotation(eps, eta)
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bases', action='store_true', help='also verify the repository base circuits')
    args = parser.parse_args()
    carrier()
    for delta in (-1, 1):
        equal_angle(delta)
    cost, refined = counts()
    print('Child identities, four rotation sign cases and counts through m=64 verified.')
    print('Simple construction L_10 =', cost[10], 'and L_16 =', cost[16])
    print('Refined construction T_10 =', refined[10], 'and T_16 =', refined[16])
    if args.bases:
        bases()
