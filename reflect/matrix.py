"""Direct all-coefficient proof of ABFMA 3. Only integer arithmetic.
Encode z by B modulo B^(n/2)+1. B exceeds the 1-norm of every cleared
output coefficient difference. A zero residue thus proves the polynomial
is zero, by the leading digit bound. B is not a probabilistic fingerprint.
"""

import sys, gzip
from functools import lru_cache


def plus(s, t):
    d = max(s[0], t[0])
    return d, (s[1] << (d - s[0])) + (t[1] << (d - t[0]))


def times(s, t):
    return s[0] + t[0], s[1] * t[1]


def parse(lines):
    f = iter(lines)
    name, ver, size, kind = next(f).split()
    n = int(size)
    assert (name, ver) == ("ABFMA", "3") and n >= 2 and n & (n - 1) == 0
    assert kind in ("real", "complex")
    lanes = 1 + (kind == "complex")
    modes = [()]
    bounds = [(0, 1)]
    ops = []
    wires = [(0, 1)] * (lanes * n + 1)
    out = []
    last = {}
    for line in f:
        tag, *rest = line.split()
        v = list(map(int, rest))
        if tag == "Y":
            assert len(v) == 2 and 0 < v[0] < len(wires) and 0 <= v[1] < len(wires)
            assert (v[1] == 0) == (lanes == 1 and len(out) in (0, n))
            out += v
            continue
        assert not out
        if tag == "C":
            p, *args = v
            assert len(args) % 2 == 0 and abs(p) <= 128
            factors = []
            if p & 1:
                assert n >= 8
                factors.append(n // 8)
            q = (p + 1) // 2
            b = (max(0, -q), 1 << max(q, 0))
            for x, m in zip(args[::2], args[1::2]):
                assert 3 <= abs(m) < n.bit_length() and 0 < 4 * x < 1 << abs(m)
                factors.append((1 if m > 0 else -1) * x * (n >> abs(m)))
            for k in factors:
                b = times(b, (1, 2) if k > 0 else (0, n // (4 * (k & -k))))
            modes.append((q, tuple(factors)))
            bounds.append(b)
        elif tag == "D":
            a, b = v
            assert min(a, b) >= 0 and max(a, b) < len(modes)
            modes.append((None, a, b))
            bounds.append(plus(bounds[a], bounds[b]))
        else:
            assert tag == "F"
            x, y, c = v
            assert 0 < abs(x) < len(wires) and 0 < abs(y) < len(wires) and 0 <= c < len(modes)
            last[abs(x)] = last[abs(y)] = len(wires)
            wires.append(plus(wires[abs(x)], times(wires[abs(y)], bounds[c])))
            ops.append((x, y, c))
    assert len(out) == (2 * n if lanes == 2 else n + 2)
    width = max(plus(wires[i], (1, 2))[1].bit_length() for i in out)
    return n, lanes, width, modes, ops, last, out


def check(lines):
    if not __debug__:
        raise RuntimeError("assertions required")
    n, lanes, w, modes, ops, last, out = parse(lines)
    W = n // 2 * w
    mod = (1 << W) + 1
    half = 1 << (W - 1)
    mask = (1 << W) - 1

    def fold(x):
        if x > half:
            return x - mod
        if x < -half:
            return x + mod
        return x

    def shift(x, k):
        # Signed cyclic shift, with z^(n/2) = -1.
        if k < 0:
            return -shift(x, k + n // 2)
        s = k * w
        return fold(((x << s) & mask) - (x >> (W - s)))

    def halve(x):
        if x & 1:
            x += mod if x < 0 else -mod
        return x >> 1

    def scale(x, i):
        if not i or not x:
            return x
        arg = modes[i]
        q = arg[0]
        if q is None:
            return fold(scale(x, arg[1]) + scale(x, arg[2]))
        for k in arg[1]:
            if k > 0:
                x = halve(fold(shift(x, k) + shift(x, -k)))
            else:
                k = -k
                count = n // (4 * (k & -k))
                x = shift(x, k)
                # 2 z^k/(1+z^(2k)) = z^k (1-r)(1+r^2)..., r^count=-1.
                a = 1
                while a < count:
                    h = (2 * k * a) % n
                    b = shift(x, h % (n // 2))
                    x = fold(x - b if (a == 1) ^ (h >= n // 2) else x + b)
                    a *= 2
        for _ in range(abs(q)):
            x = fold(x + x) if q > 0 else halve(x)
        return x

    def cosine(k):
        k %= n
        if k > n // 2:
            k = n - k
        if k == 0:
            return 1
        if k == n // 2:
            return -1
        return halve((1 << (k * w)) - (1 << ((n // 2 - k) * w)))

    # Use integer labels for repeated coefficients so memoization does not
    # need to compare long integers for every input of every instruction.
    basis = [0] + [cosine(k) for k in range(n // 2 + 1)]
    labels = {v: i for i, v in enumerate(basis)}
    labels[0] = 0
    if n >= 4:
        basis[1 + n // 4] = None
    table = [labels[cosine(k)] for k in range(n)]
    A = [None] + [{i: labels[1]} for i in range(lanes * n)] + [None] * len(ops)
    index = {v: i for i, v in enumerate(out) if v}
    assert len(index) == n * lanes

    def test(wire, row):
        k = index[wire]
        for j in range(lanes * n):
            phase = (k // 2) * (j // lanes)
            if k % 2 != j % lanes:
                if n == 2:
                    assert row.get(j, 0) == 0
                    continue
                phase += n // 4 if j % lanes else -n // 4
            assert row.get(j, 0) == table[phase % n], (k, j)

    for i in range(1, lanes * n + 1):
        if i in index:
            test(i, A[i])

    # Periodically release the packed integers of dead coefficients.
    # Their small label IDs are permanent, so existing rows remain valid.
    def intern(v):
        idx = labels.get(v)
        if idx is None:
            idx = len(basis)
            labels[v] = idx
            basis.append(v)
        return idx

    @lru_cache(maxsize=65536)
    def value(a, b, c):
        x = basis[abs(a)]
        y = scale(basis[abs(b)], c)
        return intern(fold((x if a >= 0 else -x) + (y if b >= 0 else -y)))

    width = lanes * n
    live = set(range(1, width + 1))
    threshold = max(3000, 110000000 // (W // 8 + 100))
    for t, (a, b, c) in enumerate(ops, width + 1):
        left, right = A[abs(a)], A[abs(b)]
        sa, sb = (1 if a > 0 else -1), (1 if b > 0 else -1)
        row = left.copy() if sa == 1 else {j: value(-v, 0, 0) for j, v in left.items()}
        for j, v in right.items():
            entry = value(row.get(j, 0), sb * v, c)
            if entry:
                row[j] = entry
            else:
                row.pop(j, None)
        if t in index:
            test(t, row)
        if t in last:
            A[t] = row
            live.add(t)
        for z in {abs(a), abs(b)}:
            if last[z] == t:
                live.remove(z)
                A[z] = None
        if len(basis) > threshold:
            keep = set(table)
            keep.add(0)
            for z in live:
                keep.update(A[z].values())
            for i, x in enumerate(basis):
                if x is not None and i not in keep:
                    del labels[x]
                    basis[i] = None
            value.cache_clear()
            threshold = len(basis) + max(2500, 50000000 // (W // 8 + 100))
    return n, len(ops), w, len(out) * n * lanes


if __name__ == "__main__":
    for path in sys.argv[1:]:
        with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="ascii") as f:
            print(path, *check(f), flush=True)
