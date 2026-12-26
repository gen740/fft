"""Check ideal phases and report logical scalar costs of archived native plans.

The checks are algebraic and guard selected source expressions. They do not
model rounding, inactive padding lanes, instructions or compiler behavior.
"""
import csv
from functools import lru_cache
import io
from itertools import product
import math
from pathlib import Path
import re
import subprocess
import sys
import verify_smooth as smooth
import verify_power as power

if not __debug__:
    raise SystemExit('assertions required')
here=Path(__file__).resolve().parent


def run(script):
    text=subprocess.check_output([sys.executable,'-B',here/script],text=True)
    return list(csv.DictReader(io.StringIO(text)))


def triplet(row):
    return tuple(int(row[key]) for key in ('add','mul','fma'))


def total(*terms):
    return tuple(sum(n*t[k] for n,t in terms) for k in range(3))


def guard(filename,*steps):
    body=''.join((here/filename).read_text().split())
    for pattern in steps:
        assert ''.join(pattern.split()) in body,pattern


guard('generic.cpp', 'm(n/(l*r))','double p=2.*j/(l*r);','__cospi(k*p)','__sinpi(k*p)',
      'a[u]=zipload(x,n,(j+m*u)*l+k,false,two);','auto pos=(j*R+t)*l+k;',
      'a[u]=rotate(a[u],phase[(k/2)*(R-1)+u-1]);',
      'roots[(k*j)%R]', 'vdupq_n_f64(__cospi(2.*a/r))', 'vdupq_n_f64(__sinpi(2.*a/r))')
guard('plan.cpp','chirp[i]=phase(i*i,2*n);','put(a.data(),m,m-i,false,std::conj(chirp[i]));',
      'chirp[i]*read(x,n,i,packed)','chirp[j]*C(b[j],-b[j+m])',
      'put(a.data(),m,i,false,phase(k,n));','k=k*g%n;',
      'read(x,n,perm[i?m-i:0],packed)','put(y,n,perm[j],packed,x0+C(b[j],-b[j+m]));',
      'put(y,n,0,packed,x0+read(b.data(),m,0,false));',
      'filter[i]=read(b.data(),m,i,false)/double(m);',
      'auto w=tiled::rotate(z,h);','{w.r,-w.i}', 'return {__cospi(a),__sinpi(a)};')


@lru_cache(None)
def check_convolution(kind,n,m):
    # F+ followed by F- has kernel sum_l omega_m^((a-b)l) = m [a=b].
    # The filter contains 1/m. Conjugation on both sides converts F+ to F-.
    if kind=='Bluestein':
        assert m>=2*n-1
        # Formal quadratic coefficients of j^2+k^2-(j-k)^2-2jk.
        assert tuple(a+b-c-d for a,b,c,d in zip((1,0,0),(0,0,1),(1,-2,1),(0,2,0)))==(0,0,0)
        assert len({j%m for j in range(1-n,n)})==2*n-1
        for j in range(n):
            assert pow(j,2,2*n)==pow(-j,2,2*n)
    else:
        assert kind=='Rader' and m==n-1
        ps=[p for p in (2,3,5,7,11,13) if m%p==0]
        g=next(a for a in range(2,n) if all(pow(a,m//p,n)!=1 for p in ps))
        perm=[pow(g,i,n) for i in range(m)]
        assert sorted(perm)==list(range(1,n)) and pow(g,m,n)==1
        for i in range(m):
            assert perm[i]*perm[-i]%n==1
            assert g*perm[i]%n==perm[(i+1)%m]
        # By induction perm[j] perm[-i] = perm[j-i] for all j.


def ct(n,name,old):
    terms=[]
    l=1
    for item in name.split('.')[1:]:
        r=int(item.removesuffix('s'))
        assert n%(r*l)==0
        # For position u+r*w and output k+l*t the phase numerator is
        # r*w*k + u*k + l*u*t mod r*l. Bilinearity reduces to unit digits.
        for u,w,k,t in product(range(2),repeat=4):
            assert ((u+r*w)*(k+l*t)-r*w*k-u*k-l*u*t)%(l*r)==0
        if item.endswith('s'):
            assert not old and r==8 and l>1 and not l&(l-1)
            power.check_stage(r,l)
            base=(5,2,56)
        else:
            if r in (7,11,13):
                base=total((r*(r-1),(2,2,2)))  # complex product and accumulation
            else:
                base=short[old][r]
            if l>1:
                base=total((1,base),(r-1,(0,2,2)))
        terms.append((n//r,base))
        l*=r
    assert l==n
    return total(*terms)


def cost(n,plan,old):
    match=re.fullmatch(r'(Rader|Bluestein)(\d+)-(.+)',plan)
    if match:
        kind,m,inner=match.groups()
        m=int(m)
        check_convolution(kind,n,m)
        # Ordinary std::complex operations are separate multiplies and adds.
        # The explicit NEON pointwise product uses two mul and two FMA.
        outer=(2*n,0,0) if kind=='Rader' else (4*n,8*n,0)
        return total((2,cost(m,inner,old)),(m-m%2,(0,2,2)),(m%2,(2,4,0)),(1,outer))
    if plan.startswith(('AVX','Flat/','Big2/','Big4/')):
        import verify_avx
        return verify_avx.cost(n,plan)
    if plan.startswith('CT'):
        return ct(n,plan,old)
    return known[n,old,plan]


def prepare():
    global known,short
    power.check_tiled()
    shared={2:(4,0,0)}
    for d in (3,5):
        shared[d]=smooth.check(smooth.smooth,'D',d)
    short={o:{**shared,**{d:power.codelet(d,o) for d in (4,8,16,32)}} for o in (False,True)}
    known={}
    for length,options in re.findall(r'\{(\d+),\{(build<[^}]+)\}\}',power.code):
        n=int(length)
        for option in re.findall(r'build<([^>]+)>',options):
            values=list(map(int,option.split(',')))
            if len(values)==5:
                values.append(0)
            power.check_shape(n,*values)
            p,b,q,r,first,late=values
            for old in (False,True):
                name=('diamond' if old else 'tile')+str(r)+(('d' if old else 'b') if first else 'p')
                name+=''.join('x'+str(d) for d in (q,b,p) if d!=1)+['','f','t'][late]
                known[n,old,name]=tuple(power.counts(n,*values,old,short))
    for n,_,shape in smooth.shapes():
        p,q,r=shape
        for old in (False,True):
            name=('old-' if old else '')+f'smooth-{r}x{q}x{p}'
            known[n,old,name]=smooth.costs(short[old],old,p,q,r)
    for row in run('odd_dev/verify_odd.py'):
        known[int(row['n']),False,'PFA-'+row['a']+'x'+row['b']]=triplet(row)
    fixed={r['kernel']:triplet(r) for path in ('../large/verify.py','../tiled/verify.py') for r in run(path)}
    # Exact1024 lowers the archived straight-line program. Signed unit
    # multipliers count as adds even where the SIMD lowering emits an FMA.
    with (here/'../../results/counts.csv').open() as f:
        exact=triplet(next(r for r in csv.DictReader(f) if r['n']=='1024'))
    assert exact==(4262,0,17978)
    known[1024,False,'Exact1024']=exact
    known[1024,False,'fixed1024']=fixed['Fast1024']
    known[65536,False,'fixed65536']=fixed['Scaled65536']
    known[65536,True,'Diamond4-65536']=fixed['Diamond']


def main():
    subprocess.run([sys.executable,'-B',here/'verify_smooth.py'],check=True,stdout=sys.stderr)
    prepare()
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('experiment n layout method plan add mul fma ops flops'.split())
    for folder in (list(map(Path,sys.argv[1:])) or [here/'results',here/'revision']):
        with (folder/'plans.csv').open() as f:
            for r in csv.DictReader(f):
                method=r['method']
                if method in ('fftw','vdsp_fft','vdsp_dft','fftw_estimate',
                              'fftw_measure','fftw_patient','fftw_exhaustive'):
                    continue
                n=int(r['n'])
                a=cost(n,r['plan'],method=='diamond')
                out.writerow([folder.name,n,r['layout'],method,r['plan'],*a,sum(a),sum(a)+a[2]])


if __name__=='__main__':
    main()
