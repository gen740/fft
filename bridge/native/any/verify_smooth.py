"""Exact short-transform checks for smooth.cpp and generic.cpp, using the stdlib.

Read the source formulas for radices 3 and 5. Run them in Q[w]/Phi_(4r)
on the standard basis, interpreting the rounded literals as the indicated
algebraic constants. Also check radix-10 scale absorption and CRT indexing.
This is a source-level identity check, separate from floating-point tests.
"""
import ast
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
import argparse
from math import gcd
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("run without -O so that checks are enabled")

HERE = Path(__file__).resolve().parent


def compact(path):
    return re.sub(r"\s+", "", re.sub(r"//[^\n]*", "", path.read_text()))


smooth = compact(HERE / "smooth.cpp")
generic = compact(HERE / "generic.cpp")


def check(source, variable, r):
    # w = exp(2 pi i/(4r)).  Phi_(4r) = sum_{j=0}^{r-1} (-1)^j w^(2j).
    dim = 2*(r-1)

    def reduce_poly(c):
        while len(c) > dim:
            v = c.pop()
            for j in range(r-1):
                c[len(c)-dim+2*j] -= (-1)**j * v
        return tuple(c + [0]*(dim-len(c)))

    def root(k):
        return reduce_poly([0]*(k % (4*r)) + [1])

    def add(x, y):
        return tuple(a+b for a, b in zip(x, y))

    def scale(x, c):
        return tuple(a*c for a in x)

    def neg(x):
        return scale(x, -1)

    def mul(x, y):
        out = [0]*(2*dim-1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                out[i+j] += a*b
        return reduce_poly(out)

    def cos(k):
        return scale(add(root(4*k), root(-4*k)), Fraction(1, 2))

    def sin(k):
        return scale(add(root(4*k-r), neg(root(-4*k-r))), Fraction(1, 2))

    # Check that the source decimal literals round to the intended doubles.
    # The exact circuit instead uses these cyclotomic-field elements.
    with localcontext() as ctx:
        ctx.prec = 70
        s5 = Decimal(5).sqrt()
        literals = {.25: scale(root(0), Fraction(1, 4)), .5: scale(root(0), Fraction(1, 2))}
        if r == 3:
            literals[float(Decimal(3).sqrt()/2)] = sin(1)
        else:
            literals.update({
                float((s5-1)/4): cos(1),
                float((s5+1)/4): neg(cos(2)),
                float((10+2*s5).sqrt()/4): sin(1),
                float((s5-1)/2): scale(cos(1), 2),
                float(s5/4): scale(add(cos(1), neg(cos(2))), Fraction(1, 2)),
            })
            assert mul(sin(1), scale(cos(1), 2)) == sin(2)

    # Accept only inputs, calls, constants and variable names used in these
    # codelets. No C++ or Python code from the parsed expression is executed.
    body = source.split(f"ifconstexpr({variable}=={r}){{")[1].split("}else")[0]
    body = body.replace("constexprdouble", "").replace("constauto", "").replace("auto", "")
    defs, outputs = body.split("return{")
    defs = re.split(r";|,(?=\w+=)", defs.rstrip(";"))
    outputs = ast.parse("[" + outputs.removesuffix("};") + "]", mode="eval").body

    for col in range(r):
        env = {}
        count = [0, 0, 0]
        x = [root(0) if j == col else (0,)*dim for j in range(r)]

        def read(node):
            if isinstance(node, ast.Name):
                return env[node.id]
            if isinstance(node, ast.Constant):
                return literals[node.value]
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
                return neg(read(node.operand))
            if isinstance(node, ast.Subscript) and node.value.id == "a":
                return x[node.slice.value]
            assert isinstance(node, ast.Call)
            op = node.func.id
            if op == "get":
                return x[node.args[0].value]
            a = [read(arg) for arg in node.args]
            if op == "times_i":
                return mul(root(r), a[0])
            count[0 if op in ("add", "sub") else 2] += 2
            if op == "add":
                return add(*a)
            if op == "sub":
                return add(a[0], neg(a[1]))
            assert op in ("axpy", "plus_c")
            return add(a[0], mul(a[1], a[2]))

        for line in defs:
            name, expr = line.split("=")
            env[name] = read(ast.parse(expr, mode="eval").body)
        assert [read(out) for out in outputs.elts] == [root(4*col*k) for k in range(r)]
    return tuple(count)


def check_scaled10():
    # For p=(2j+5)%10 the normalized operand is b*(1+i*t).
    # Re and Im of a +/- c*b*(1+i*t) are respectively
    # a.r +/- (c*b.r - s*b.i), a.i +/- (c*b.i + s*b.r), since c*t=s.
    scaled = smooth.split("structScaled10{")[1].split("structTwiddles")[0]
    for part in (
        "direct[0]=Fast1024::coefficient(5,k,10*l);",
        "direct[i]=Fast1024::coefficient(2*i,k,10*l);",
        "autoz=Fast1024::coefficient((2*i+5)%10,k,10*l);",
        "cosine[i-1]=z.r;tangent[i-1]=z.i/z.r;",
        "autox=get(0),y=rotate(get(5),direct[0]);u[0]=add(x,y);v[0]=sub(x,y);",
        "autoa=rotate(get(2*j),direct[j]),b=get((2*j+5)%10);",
        "Vt=tangent[j-1],d=cosine[j-1];",
        "autore=vfmsq_f64(b.r,b.i,t),im=vfmaq_f64(b.i,b.r,t);",
        "u[j]={vfmaq_f64(a.r,re,d),vfmaq_f64(a.i,im,d)};",
        "v[j]={vfmsq_f64(a.r,re,d),vfmsq_f64(a.i,im,d)};",
        "autoa=codelet<5,true>([&](inti){returnu[i];});",
        "autob=codelet<5,true>([&](inti){returnv[i];});",
        "if(l>100)returnfalse;",
        "for(intp:{1,3,7,9})for(intk=0;k<l;++k)if((4*p*k)%(20*l)==10*l)returnfalse;",
    ):
        assert part in scaled, part
    order = ",".join(f"{'ab'[m%2]}[{m%5}]" for m in range(10))
    assert "return{" + order + "};" in scaled
    assert "d==10&&fuse&&Scaled10::admissible(l)" in smooth
    # cos(2*pi*p*k/(10*l)) vanishes iff 4*p*k/(10*l) is an odd integer.
    # Otherwise the distance to a pole is >= pi/(20*l) >= pi/2000.
    for l in range(2, 101, 2):
        for p in (1, 3, 7, 9):
            for k in range(l):
                q, rem = divmod(4*p*k, 10*l)
                assert ((4*p*k) % (20*l) == 10*l) == (rem == 0 and q % 2 == 1)


def check_crt():
    assert "returnget((b*j+a*k)%D);" in smooth
    assert "y[m]=out[m%b][m%a];" in smooth
    for d in (6, 10, 12, 15, 20, 24, 40):
        a = 3 if d % 3 == 0 else 5
        b = d//a
        assert gcd(a, b) == 1
        slots = set()
        for j in range(a):
            for k in range(b):
                n = (b*j+a*k) % d
                slots.add(n)
                for m in range(d):
                    assert (n*m - b*j*(m%a) - a*k*(m%b)) % d == 0
        assert len(slots) == d

    # In scaled8 the only normalized p are 1,2,3,5,6,7. A pole requires
    # 2*l dividing p*k. For l a power of two and each such p, gcd(p,2*l)
    # is 1 or 2, so l divides k. The only possibility k=0 has cosine 1.
    assert "d==8&&fuse&&!(l&(l-1))" in smooth
    assert "r==8&&l>1&&std::has_single_bit(unsigned(l))" in generic


tiled = compact(HERE.parent / "tiled" / "plan.hpp")
assert "Zadd(Za,Zb){return{a.r+b.r,a.i+b.i};}" in tiled
assert "Zsub(Za,Zb){return{a.r-b.r,a.i-b.i};}" in tiled
assert "Zrotate(Zz,Zc){return{vfmsq_f64(z.r*c.r,z.i,c.i),vfmaq_f64(z.i*c.r,z.r,c.i)};}" in tiled
assert "doubleu=2.*p*k/n,v=2.*p*(k+1)/n;return{{__cospi(u),__cospi(v)},{__sinpi(u),__sinpi(v)}};" in tiled
assert "Zplus_c(Zx,Zy,doublec){return{vfmaq_n_f64(x.r,y.r,c),vfmaq_n_f64(x.i,y.i,c)};}" in smooth
assert "Ztimes_i(Za){return{-a.i,a.r};}" in smooth
assert "Zaxpy(Za,Zb,doublet){return{vfmaq_n_f64(a.r,b.r,t),vfmaq_n_f64(a.i,b.i,t)};}" in generic
assert "Ztimes_i(Zu){return{-u.i,u.r};}" in generic

def shapes():
    radices = list(map(int, re.search(r"radices\[\]=\{([0-9,]+)\}", smooth)[1].split(",")))
    price = {int(k): int(v) for k, v in re.findall(r"case(\d+):return(\d+);", smooth)}
    plans = {}
    for p, q, r in product(radices, repeat=3):
        n = p*q*r
        if n < 12 or n > 16384 or n % 4 or n & (n-1) == 0:
            continue
        if r % 2 or p*q % 2 or p > 20 or q > 20:
            continue
        score = sum(price.get(t, 29) for t in (p, q, r))
        if q == 8 and r & (r-1) == 0:
            score -= 8
        score += 18*(p >= 16) + 12*(q >= 16) - 10*(r >= 16)
        plans.setdefault(n, []).append((score, (p, q, r)))
    for n in sorted(plans):
        for mode, (_, shape) in enumerate(sorted(plans[n], key=lambda x: x[0])[:6]):
            yield n, mode, shape


def check_shape(p, q, r):
    assert not (p*q % 2 or r % 2)
    # Split the input and output indices into three digits. Both phase
    # exponents are bilinear so it suffices to compare their 3x3 entries.
    for j, u, v in ((1,0,0), (0,1,0), (0,0,1)):
        for s, t, m in ((1,0,0), (0,1,0), (0,0,1)):
            n = j+p*(u+q*v)
            k = s+r*(t+q*m)
            e = p*q*v*s + p*u*(s+r*t) + j*(s+r*(t+q*m))
            assert (e-n*k) % (p*q*r) == 0


def costs(table, old, p, q, r):
    def base(d, i):
        if d in table:
            return table[d][i]
        a = 3 if d % 3 == 0 else 5
        b = d//a
        assert gcd(a, b) == 1 and a*b == d
        return b*base(a, i) + a*base(b, i)

    def stage(d, l, i):
        # Count the source operations, including any identity rotations
        # present within the vectors. Twiddle coefficients are precomputed.
        if not old and d == 8 and l & (l-1) == 0:
            return (5, 2, 56)[i]  # see tiled/verify.py
        if not old and d == 10 and l <= 100 and all(
            (4*p*k) % (20*l) != 10*l for p in (1,3,7,9) for k in range(l)
        ):
            # Five direct rotations, four normalized rotations, one plain
            # pair, four scaled pairs and two length-5 transforms.
            return (4, 10, 34)[i] + 2*base(5, i)
        return base(d, i) + (d-1)*(0, 2, 2)[i]

    return [p*q*base(r, i) + p*r*stage(q, r, i) + q*r*stage(p, q*r, i)
            for i in range(3)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", action="store_true", help="output arithmetic counts by smooth mode")
    args = parser.parse_args()
    shared = {2: (4, 0, 0)}
    for n in (3, 5):
        shared[n] = check(smooth, "D", n)
        check(generic, "R", n)
    check_scaled10()
    check_crt()

    for part in (
        "read<Packed>(x,pq*R,j+pq*k)",
        "tmp[(R/2)*j+s]=low(y[s*2],y[s*2+1])",
        "tmp[(R/2)*(j+1)+s]=high(y[s*2],y[s*2+1])",
        "tw.eval<Q,New>(s,[&](intq){returntmp[(j+p*q)*h+s];})",
        "stage[(t*h+s)*p+j]=y[t]",
        "tw.eval<P,New>(i,[&](intj){returnstage[i*P+j];})",
        "write<Packed>(dst,2*P*k,2*(t*k+i),y[t])",
        "h(a.r/2),k(h*a.q),m(a.q,a.r,a.fresh),t(a.p,a.q*a.r,a.fresh)",
        "table[(d-1)*(i/2)+p-1]=Fast1024::coefficient(p,i,d*l)",
        "p?rotate(z,table[j*(D-1)+p-1]):z",
    ):
        assert part in smooth, part
    if args.counts:
        # Reuse the neighboring verifier for the generated 4/8/16/32 kernels.
        from verify_power import codelet
        tables = {o: {**shared, **{d: codelet(d, o) for d in (4, 8, 16, 32)}}
                  for o in (False, True)}
        print("n,mode,old,add,mul,fma,ops,flops")

    matches = list(shapes())
    for n, mode, shape in matches:
        check_shape(*shape)
        if args.counts:
            for old, table in tables.items():
                counts = costs(table, old, *shape)
                print(n, mode, int(old), *counts, sum(counts), sum(counts)+counts[2], sep=",")
    if not args.counts:
        print("OK: radix 3 and 5 in smooth/generic, scaled10 formula and guards, CRT indices,",
              len(matches), "smooth phase decompositions")


if __name__ == "__main__":
    main()
