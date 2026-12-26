"""Verify the witness against a direct Fourier expansion of each stage."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from verify_fused import Replay, cs
from check import Split


def nonempty(groups):
    return [a for g in groups for a in g if a is not None]


def terms(*entries):
    # A missing lane in a single real transform is identically zero.
    # Reject a partially missing linear form instead of dropping terms.
    if any(sign and not wire for wire, sign, _ in entries):
        assert all(not sign or not wire for wire, sign, _ in entries)
        return {}
    row = {}
    for wire, sign, c in entries:
        if not sign:
            continue
        assert wire and (abs(wire), c) not in row
        row[abs(wire), c] = sign if wire > 0 else -sign
    return row


def half(j, n):
    j %= n
    return (j, 1) if 2 * j <= n else (n - j, -1)


class Reflected(Split):
    def signed(self, tag, src, want):
        # K labels can be signed wires. Transfer each such sign into
        # the coefficient comparison, without changing a single F gate.
        stream = self.f
        block = []
        for line in stream:
            head, *fields = line.split()
            if head == tag:
                break
            assert head in ("C", "F")
            block.append(line)
        else:
            raise ValueError("incomplete reference")
        ids = list(map(int, fields))
        assert len(ids) == len(want)
        block.append(tag + " " + " ".join(str(abs(v)) for v in ids))
        expect = [{key: (y if i > 0 else -y) for key, y in u.items()} for i, u in zip(ids, want)]
        self.f = iter(block)
        try:
            self.read(tag, [tuple(map(abs, s)) for s in src], expect)
            assert next(self.f, None) is None
        finally:
            self.f = stream
        return list(zip(ids[::2], ids[1::2]))

    def symmetric(self, n, step, offsets):
        # Fourier transform of a scalar signal extended linearly to a
        # pair of independent signals. No conjugation of complex inputs.
        g = len(offsets)
        if n <= 2:
            return [(w, None) for w in Replay.part(self, n, step, offsets)]
        r = n // 4
        ev = self.symmetric(2 * r, 2 * step, offsets)
        bc = self.symmetric(r, 4 * step, [u + s * step for u in offsets for s in (1, -1)])
        result = [None] * (g * (2 * r + 1))
        for h in range(r // 2 + 1):
            peaks = list(dict.fromkeys(half(k, n)[0] for k in range(h, n, r)))
            for j in range(g):
                src = set()
                want = []
                for k in peaks:
                    a, t = half(k, 2 * r)
                    b, w = half(k, r)
                    A = ev[j * (r + 1) + a]
                    B = bc[2 * j * (r // 2 + 1) + b]
                    C = bc[(2 * j + 1) * (r // 2 + 1) + b]
                    src.update(nonempty((A, B, C)))
                    s0, c = cs(n, k)
                    s1, d = cs(n, k - r)
                    for line in (0, 1):
                        if line and k in (0, 2 * r):
                            continue
                        for lane in (0, 1):
                            z = []
                            if A[line]:
                                z.append((A[line][lane], t if line else 1, ()))
                            if B[line]:
                                z.append((B[line][lane], s0 * (w if line else 1), c))
                            if C[1 - line]:
                                z.append((C[1 - line][lane], s1 * (1 if line else -w), d))
                            want.append(terms(*z))
                it = iter(self.signed("K", src, want))
                for k in peaks:
                    address = j * (2 * r + 1) + k
                    assert result[address] is None
                    result[address] = next(it), (None if k in (0, 2 * r) else next(it))
                assert next(it, None) is None
        assert None not in result
        return result


class Twined(Reflected):
    early = ()

    def part(self, n, step, offsets):
        if self.real:
            assert self.kind == "real" and not self.variable
            y = self.symmetric(n, step, offsets)
            assert all(
                a[0] > 0 and a[1] == 0 and (b is None or (b[0] > 0 and b[1] == 0)) for a, b in y
            )
            return [(a[0], b[0] if b else 0) for a, b in y]
        if self.n <= 8:
            return Split.part(self, n, step, offsets)
        assert (
            self.kind == "complex"
            and not self.variable
            and offsets == [0]
            and step == 1
            and n >= 8
        )
        r = n // 4
        even = self.symmetric(2 * r, 2, [0])
        odd = self.symmetric(r, 4, [1, -1])
        # Each input x_j is itself complex, so form the three Fourier
        # coefficients A, B, C as cos + i sin, using the correct half.
        result = [None] * n
        for k in range(r // 2 + 1):
            want = []
            src = set()
            keys = list(dict.fromkeys((sgn * k + j * r) % n for sgn in (1, -1) for j in range(4)))
            for j in keys:
                b, s = half(j, 2 * r)
                a, t = half(j, r)
                u = even[b]
                v = odd[a]
                w = odd[a + r // 2 + 1]
                src.update(nonempty([u, v, w]))
                c, H = cs(n, j)
                d, G = cs(n, j - r)
                for lane in (0, 1):
                    row = []
                    for pair, p, h, l, sigma in (
                        (u, 1, (), lane, s),
                        (v, c, H, lane, t),
                        (w, d * (1 if lane else -1), G, 1 - lane, t),
                    ):
                        row.append((pair[0][l], p, h))
                        if pair[1]:
                            row.append((pair[1][1 - l], p * sigma * (1 if l else -1), h))
                    want.append(terms(*row))
            out = self.signed("TOP", src, want)
            for j, y in zip(keys, out, strict=True):
                assert result[j] is None
                result[j] = y
        assert None not in result
        return result

    def symmetric(self, n, step, offsets):
        if len(offsets) != 2 or n < 16:
            return super().symmetric(n, step, offsets)
        from verify import angle, product, invert

        r = n // 4
        # Two independent even DFTs and odd sum/difference DFTs.
        even = [self.symmetric(2 * r, 2 * step, [u]) for u in offsets]
        odd = []
        for u in offsets:
            odd.append(self.symmetric(r, 4 * step, [u + step, u - step]))
        A = self.join_axis(*even, "J")
        dest = [None] * (2 * (2 * r + 1))
        for k in range(r // 2 + 1):
            l = k + r // 2 + 1
            inp = [v for p in odd for v in (p[k], p[l])]
            want = []
            if not k or 2 * k == r:
                formulas = [((0, 0, 1, ()),), ((1, 0, 1, ()),)]
            else:
                t = product(angle(n, r - k), invert(angle(n, k)))
                # Real and sine parts of the odd contributions at k and k+r.
                formulas = [
                    ((0, 0, 1, ()), (1, 1, -1, t)),
                    ((0, 1, 1, ()), (1, 0, 1, t)),
                    ((1, 1, -1, ()), (0, 0, -1, t)),
                    ((1, 0, 1, ()), (0, 1, -1, t)),
                ]
            for rule in formulas:
                for h in (1, -1):
                    for lane in (0, 1):
                        want.append(
                            terms(
                                *[
                                    (inp[j + off][t][lane], s * sig, w)
                                    for j, t, s, w in rule
                                    for off, sig in [(0, 1), (2, h)]
                                ]
                            )
                        )
            ports = self.signed("D", nonempty(inp), want)
            peaks = list(dict.fromkeys(half(k + i * r, n)[0] for i in range(4)))
            for h in (0, 1):
                want = []
                src = set()
                for j in peaks:
                    a, conj = half(j, 2 * r)
                    ev = A[h * (r + 1) + a]
                    for imag in (0, 1):
                        if imag and j in (0, 2 * r):
                            continue
                        cos = angle(n, k) if k else ()
                        if j == r:
                            pair, sgn = 1, 1
                        elif k and k * 2 != r and j in (k + r, r - k):
                            pair, sgn = imag + 2, (1 if j == k + r else -1)
                        else:
                            pair, sgn = imag, (1 if j == k else -1)
                        for lane in (0, 1):
                            expr = []
                            if ev[imag]:
                                src.add(ev[imag])
                                expr.append((ev[imag][lane], conj if imag else 1, ()))
                            if j != r or imag:
                                port = ports[2 * pair + h]
                                src.add(port)
                                expr.append(
                                    (
                                        port[lane],
                                        sgn * ((-conj if pair == 3 else conj) if imag else 1),
                                        cos,
                                    )
                                )
                            want.append(terms(*expr))
                col = iter(self.signed("Y4", src, want))
                for j in peaks:
                    address = h * (2 * r + 1) + j
                    assert dest[address] is None
                    dest[address] = next(col), None if j in (0, 2 * r) else next(col)
                assert next(col, None) is None
        assert None not in dest
        return dest

    def join_axis(self, a, b, tag):
        goals = [
            terms((i, 1, ()), (j, s, ()))
            for s in (1, -1)
            for x, y in zip(nonempty(a), nonempty(b), strict=True)
            for i, j in zip(x, y)
        ]
        it = iter(self.signed(tag, nonempty(a + b), goals))
        out = [(next(it), next(it) if v else None) for u, v in a + b]
        assert next(it, None) is None
        return out


# The original proof reader dispatches through a module-level Replay class.
# Keep our dispatch private, so a bridge verifier running alongside it is unaffected.
def _reader():
    path = Path(__file__).resolve().parents[1] / "bridge" / "verify_diamond.py"
    spec = spec_from_file_location("_reflect_checker", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    module.Replay = Twined
    return module.check


_check = _reader()


def validate(lines):
    if not __debug__:
        raise RuntimeError("enable assertions")
    return _check(iter(lines))
