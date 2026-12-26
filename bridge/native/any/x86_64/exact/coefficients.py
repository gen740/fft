"""Independent high-precision comparison of the two coefficient encodings.

The exact formulas are certified by the original proof checker. Here we
trace the signed scalar operands, each coefficient index and output order.
Nested square roots avoid using the generator's trigonometric functions.
"""
from decimal import Decimal as D, localcontext
from functools import cache
import csv
import gzip
import hashlib
from pathlib import Path
from verify import HASH

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3] / 'results'
if not __debug__:
    raise SystemExit('enable assertions')


@cache
def cosine(k, m):
    """cos(2 pi k / 2^m), using symmetry and the half-angle identity."""
    n = 1 << m
    k %= n
    k = min(k, n-k)
    if k == 0:
        return D(1)
    if 4*k == n:
        return D(0)
    if 4*k > n:
        return -cosine(n//2-k, m)
    return ((D(1)+cosine(k, m-1))/2).sqrt()


def check():
    program = gzip.decompress((ROOT/'1024.slp.gz').read_bytes())
    with (ROOT/'counts.csv').open() as f:
        row = next(r for r in csv.DictReader(f) if r['n']=='1024')
    assert hashlib.sha256(program).hexdigest()==row['slp_sha256']
    raw = gzip.decompress((HERE/'gates.txt.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==HASH
    lines = iter(raw.decode('ascii').splitlines())
    src = iter(program.decode('ascii').splitlines())
    assert next(src)=='ABFMA 3 1024 complex'
    coeff = [D(1)]
    real,imag = [],[]
    gates = 0
    max_rel = D(0)
    for s in src:
        tag,*args = s.split()
        a = list(map(int,args))
        if tag=='C':
            assert len(a)%2==1
            c = D(2).sqrt()**a[0]
            for k,m in zip(a[1::2],a[2::2]):
                q = cosine(k,abs(m))
                c = c*q if m>0 else c/q
            coeff.append(c)
        elif tag=='D':
            coeff.append(coeff[a[0]]+coeff[a[1]])
        elif tag=='F':
            x,y,c = next(lines).split()
            assert (int(x),int(y))==tuple(a[:2])
            ref = coeff[a[2]]
            val = D.from_float(float.fromhex(c))
            assert (ref==1)==(val==1)
            max_rel = max(max_rel,abs(val/ref-1))
            gates += 1
        else:
            assert tag=='Y'
            real.append(a[0])
            imag.append(a[1])
    assert gates==22240 and len(real)==len(imag)==1024
    assert real+imag==list(map(int,next(lines).split())) and next(lines,None) is None
    assert max_rel < D('2e-14')
    print(f'{gates} gates, {len(coeff)} table entries including unity, '
          f'maximum relative binary64 coefficient error {max_rel:.6E}')


if __name__=='__main__':
    with localcontext() as context:
        context.prec = 90
        check()
