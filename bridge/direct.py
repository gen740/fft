"""Exact finite reconstruction for the large second matrix audit."""
from pathlib import Path
import argparse, gzip, math, os, subprocess, tempfile
from cyclotomic import Ring
HERE=Path(__file__).resolve().parent
P=(998244353,1004535809)
def verify(f,exe):
    tag,v,n,kind=next(f).split()
    assert (tag,v,kind)==('ABFMA','3','complex')
    n=int(n)
    ring=Ring(n)
    constants=[ring.one]
    ops=[]
    out=[]
    bound=[(0,1)]*(2*n+1)
    norms=[1]
    mx=0
    for line in f:
        tag,*args=line.split()
        a=list(map(int,args))
        if tag=='Y':
            assert len(a)==2 and min(a)>0
            out.extend(a)
            for i in a:
                # Compare to a cosine or signed sine, denominator 2 and norm <= 2.
                d,x=bound[i]
                e=max(d,1)
                mx=max(mx,(x<<(e-d))+(1<<e))
            continue
        assert not out
        if tag=='F':
            i,j,k=a
            assert i*j and max(abs(i),abs(j))<len(bound) and 0<=k<len(constants)
            ops.append(a)
            d,x=bound[abs(i)]
            e,y=bound[abs(j)]
            e+=constants[k][0]
            u=max(d,e)
            bound.append((u,(x<<(u-d))+((y*norms[k])<<(u-e))))
            continue
        if tag=='C':c=ring.constant(*a)
        else:
            assert tag=='D' and len(a)==2 and min(a)>=0
            c=ring.add(*(constants[i] for i in a))
        constants.append(c)
        norms.append(sum(abs(x) for i,x in c[1]))
    assert len(out)==2*n and mx<math.prod(P)
    assert all(all(p%k for k in range(2,math.isqrt(p)+1)) for p in P)
    with tempfile.TemporaryFile('w+t') as g:
        print(n,len(constants),len(ops),file=g)
        for d,terms in constants:
            print(d,len(terms),*(v for pair in terms for v in pair),file=g)
        for row in ops:print(*row,file=g)
        print(*out,file=g)
        g.seek(0)
        assert subprocess.check_output([exe],stdin=g,text=True).strip()=='verified'
    return n,len(ops),4*n*n,n//2,mx,math.prod(P)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('sizes',type=int,nargs='+',help='transform lengths (32 and 1024 are archived)')
    p.add_argument('--circuits',type=Path,default=HERE/'results',help='directory containing N.slp.gz')
    args=p.parse_args()
    for n in args.sizes:
        if not 4<=n<=1024 or n&(n-1):
            p.error('expected powers of two from 4 to 1024')
        if not (args.circuits/f'{n}.slp.gz').is_file():
            p.error(f'missing {n}.slp.gz in {args.circuits}')
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'direct'
        subprocess.run([os.environ.get('CXX','clang++'),'-O3','-std=c++20','-pthread',HERE/'direct.cpp','-o',exe],check=True)
        print('n,flaps,entries,roots_per_prime,max_abs_numerator,product')
        for n in args.sizes:
            with gzip.open(args.circuits/f'{n}.slp.gz','rt') as f:print(*verify(f,exe),sep=',',flush=True)
