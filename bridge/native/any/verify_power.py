"""Exact mathematical check and scalar counts of power.cpp's paired menu.

Run with Python 3.10+ and assertions enabled. Checks generated small codelets
as real linear maps. The CT part is an independent mathematical reconstruction
of the indexing rules, not a proof of C++ memory accesses or floating point.
"""
from contextlib import redirect_stdout
from fractions import Fraction
from functools import lru_cache
import importlib.util
import io
from math import cos, gcd, isclose, pi
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("assertions required")
here = Path(__file__).resolve().parent
tiled = here.parent / "tiled"
code = (here / "power.cpp").read_text()
bridge = (tiled / "kernels.hpp").read_text()
diamond = (here.parent / "baseline" / "diamond_kernels.hpp").read_text()


# Sparse exact arithmetic in Q[z] / (z^16+1), z=exp(2pi i / 32).
def add(a, b):
    return {k: x for k in a.keys() | b.keys() if (x := a.get(k, 0) + b.get(k, 0))}


def mul(a, b):
    r = {}
    for j, u in a.items():
        for k, v in b.items():
            p, s = (j+k) % 16, 1 if j+k < 16 else -1
            r[p] = r.get(p, 0) + s*u*v
    return {k: v for k, v in r.items() if v}


def root(j, scale=1):
    return {j % 16: scale if j % 32 < 16 else -scale}


@lru_cache(None)
def c(j):
    return add(root(j, Fraction(1, 2)), root(-j, Fraction(1, 2)))


def sec(j):
    # (1 + z^(2j))^-1 by a finite geometric sum.
    x = {}
    for k in range(8 // gcd(j, 8)):
        x = add(x, root(j*(2*k+1), (-1)**k))
    assert mul(x, c(j)) == root(0)
    return x


def constants():
    # Hexadecimal spellings identify (rounded) implementations of the
    # algebraic constants. The proof uses only the column on the right.
    q = {
        "0x1.0000000000000p+0": root(0),
        "0x1.0000000000000p+1": root(0, 2),
        "0x1.0a210181ef62ap+0": mul(sec(1), sec(1)),
        "0x1.1517a7bdb3895p+1": mul(root(0, 2), sec(2)),
        "0x1.1c73b39ae68c8p-1": c(5),
        "0x1.1d7f23c6f1bcfp+1": mul(mul(c(2), c(2)), sec(6)),
        "0x1.2bec333018867p+0": mul(root(0, 8), mul(c(6), c(6))),
        "0x1.3b9140e9066f8p+2": mul(mul(c(1), c(1)), sec(7)),
        "0x1.3e8fd52da58f5p+0": mul(mul(c(3), c(3)), sec(5)),
        "0x1.4e7ae9144f0fcp+2": mul(root(0, 2), sec(6)),
        "0x1.561b82ab7f990p+0": mul(root(0, 2), mul(c(5), sec(3))),
        "0x1.561b82ab7f990p-1": mul(c(5), sec(3)),
        "0x1.6a09e667f3bccp+1": mul(root(0, 4), c(4)),
        "0x1.6a09e667f3bcdp+0": mul(root(0, 2), c(4)),
        "0x1.6a09e667f3bcdp-1": c(4),
        "0x1.724b6105c2f31p+0": mul(sec(3), sec(3)),
        "0x1.87de2a6aea963p-2": c(6),
        "0x1.8f8b83c69a60ap-3": c(7),
        "0x1.975f5e0553157p-2": mul(root(0, 2), mul(c(7), sec(1))),
        "0x1.975f5e0553157p-3": mul(c(7), sec(1)),
        "0x1.a827999fcef33p-1": mul(root(0, 2), mul(c(6), sec(2))),
        "0x1.a827999fcef33p-2": mul(c(6), sec(2)),
        "0x1.a9b66290ea1a3p-1": c(3),
        "0x1.d906bcf328d46p-1": c(2),
        "0x1.f6297cff75cb0p-1": c(1),
    }
    for h, v in q.items():
        # A separate numerical sanity check of the rounded literal.
        assert isclose(float.fromhex(h), sum(float(x)*cos(pi*j/16) for j, x in v.items()),
                       rel_tol=1e-14)
    return q


const = constants()


def codelet(n, old):
    text = diamond if old else bridge
    section = re.split(r"if constexpr *\(N==" + str(n) + r"\) \{", text)[1]
    lines = [line.strip() for line in section.splitlines()[1:]]
    inputs = []
    if old:
        inputs.extend(f"const Z a{j}=read(off+{j}*Step);" for j in range(n))
        inputs.extend(f"const V x{j+1}=a{j//2}.{'ri'[j%2]};" for j in range(2*n))
    else:
        for j in range(n):
            inputs.extend([f"const Z y{j}=read({j});",
                           f"const V x{2*j+1}=y{j}.r,x{2*j+2}=y{j}.i;"])
    assert lines[:len(inputs)] == inputs
    add_count = fma_count = 0
    rows = {i: {i: root(0)} for i in range(1, 2*n+1)}
    for line in lines[len(inputs):]:
        if line.startswith("return "):
            break
        dst, expr = re.fullmatch(r"const V x(\d+)=(.*);", line).groups()
        assert int(dst) == len(rows)+1
        simple = re.fullmatch(r"(-?)x(\d+)([+-])x(\d+)", expr)
        if simple:
            minus, i, op, j = simple.groups()
            coef = root(0)
            add_count += 1
        else:
            op, minus, i, j, h = re.fullmatch(
                r"vfm([as])q_n_f64\((-?)x(\d+),x(\d+),(.*)\)", expr).groups()
            coef = const[h]
            fma_count += 1
        a, b = rows[int(i)], rows[int(j)]
        x = root(0, -1 if minus else 1)
        y = mul(coef, root(0, -1 if op in ("-", "s") else 1))
        rows[int(dst)] = {k: add(mul(x, a.get(k, {})), mul(y, b.get(k, {})))
                          for k in a.keys() | b.keys()}
    out = re.findall(r"Z\{x(\d+),x(\d+)\}", line)
    assert len(out) == n and line == "return {" + ",".join(f"Z{{x{u},x{v}}}" for u,v in out) + "};"
    for k, pair in enumerate(out):
        for ri, w in enumerate(pair):
            for j in range(2*n):
                angle = (j//2)*k*(32//n)+8*(j%2-ri)
                assert rows[int(w)].get(j+1, {}) == c(angle), (n, old, k, j, ri)
    return add_count, 0, fma_count


@lru_cache(None)
def check_tiled():
    # Bind the reconstructed arithmetic to the actual rotation arguments.
    plan = re.sub(r"\s+", "", (tiled / "plan.hpp").read_text())
    assert "doubleu=2.*p*k/n,v=2.*p*(k+1)/n;" in plan
    assert "return{{__cospi(u),__cospi(v)},{__sinpi(u),__sinpi(v)}};" in plan
    assert "return{vfmsq_f64(z.r*c.r,z.i,c.i),vfmaq_f64(z.i*c.r,z.r,c.i)};" in plan
    assert "constexprdoublet=.7071067811865475244;" in plan
    table = re.search(r"constexprdoublec\[\]=\{([^}]+)\};", plan)[1]
    values = [float(x) if x != "t" else .7071067811865475244 for x in table.split(",")]
    assert len(values) == 9
    assert all(abs(x - cos(pi*j/16)) < 2e-16 for j, x in enumerate(values))
    compact = re.sub(r"\s+", "", code)
    assert re.findall(r"Fast1024::coefficient\((.*?)\);", compact) == [
        "d,2*k,D*L", "g,2*k,G*L", "a,2*k+L*p,D*L", "p,2*(K*h+k),N"]
    assert "get(a+8*g)" in compact and "z[p+t*G]=v[t];" in compact
    assert "intd=p+P*(b+B*(q+Q*j));" in compact
    assert "panel[at(base+l,b,H*t+s)]=y[t];" in compact
    assert "pstep.eval(get,K*h+k);" in compact
    assert "ifconstexpr(Late==1)y[h]=rotate(y[h],pstep.phases[p][h][k]);" in compact
    assert "intd=2*(k+K*(h+B*u));" in compact
    assert "intd=2*(start+j+K*(h+B*u));" in compact

    # Reuse the repository's separate scaled-wire proof, in Q[zeta_16].
    spec = importlib.util.spec_from_file_location("tiled_verify", tiled / "verify.py")
    verify = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verify)
    with redirect_stdout(io.StringIO()):
        scaled = tuple(verify.validate(8, True))
    return verify.check_plain16(), scaled


@lru_cache(None)
def check_stage(d, l):
    # Inner decomposition of the twiddled DFT of length d = 8*g.
    if d < 8:
        return
    g, m = d//8, d*l
    for j in range(d):
        a, b = j % 8, j // 8
        for u in range(d):
            p, t = u % g, u // g
            for k in (0, 1):  # phase affine in k
                e = 8*b*(k+l*p) + a*(k+l*p) + l*g*a*t
                assert (e - j*(k+l*u)) % m == 0
    # The scaled8 index k+l*p ranges over [0,m/8). The other six
    # nonzero inputs divide by cosine. Reject all zero denominators.
    for a in (1, 2, 3, 5, 6, 7):
        assert all((4*a*j) % (2*m) != m for j in range(m//8))


def check_shape(n, P, B, Q, R, first, late):
    assert P*B*Q*R == n and first in (0, 1) and late in (0, 1, 2)
    assert not late or B > 1
    # Both exponents are bilinear in input/output digits, so testing each
    # pair of unit digits verifies the identity for every input-output pair.
    unit = [(0,)*i + (1,) + (0,)*(3-i) for i in range(4)]
    for p, b, q, r in unit:
        j = p + P*(b+B*(q+Q*r))
        for s, t, h, u in unit:
            k = s + R*(t+Q*(h+B*u))
            e = (P*B*Q*r*s + P*B*q*(s+R*t)
                 + P*b*(s+R*(t+Q*h)) + p*k)
            assert (e-j*k) % n == 0
    check_stage(Q, R)
    check_stage(B, Q*R)
    if late != 1:
        check_stage(P, B*Q*R)


def counts(n, P, B, Q, R, first, late, old, table):
    plain, scaled = check_tiled()
    rotate = (0, 2, 2)

    def twiddled(d, i):
        if d == 1:
            return 0
        if old or d == 4:
            return table[old][d][i] + (d-1)*rotate[i]
        g = d//8
        inner = {1: (0,0,0), 2: (4,0,0), 4: plain[4]}[g]
        return 8*(inner[i]+(g-1)*rotate[i]) + g*scaled[i]

    for i in range(3):
        head = (table[old] if first else plain)[R][i]
        # The shifted rotation also executes the p=0 identity multiply.
        tail = table[old][P][i]+P*rotate[i] if late == 1 else twiddled(P, i)
        yield (n//R*head + n//Q*twiddled(Q, i) + n//B*twiddled(B, i) + n//P*tail)


def main():
    check_tiled()
    table = {o: {n: codelet(n, o) for n in (4, 8, 16, 32)} for o in (False, True)}
    print("n,mode,old,add,mul,fma,ops,flops")
    matched = 0
    for length, options in re.findall(r"\{(\d+),\{(build<[^}]+)\}\}", code):
        n = int(length)
        for mode, option in enumerate(re.findall(r"build<([^>]+)>", options)):
            args = list(map(int, option.split(",")))
            if len(args) == 5:
                args.append(0)
            check_shape(n, *args)
            for old in (False, True):
                count = list(counts(n, *args, old, table))
                print(n, mode, int(old), *count, sum(count), sum(count)+count[2], sep=",")
            matched += 1
    assert matched == code.count("build<") and matched > 0


if __name__ == "__main__":
    main()
