"""Check mathematical real constants represented by kernels.hpp and 1024 CT indices.
Independent of the generator and the optimizer. Run with assertions enabled."""
from fractions import Fraction
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("assertions required")
program = Path(__file__).with_name("kernels.hpp").read_text()

# K = Q[w]/(w^8+1), w = exp(i*pi/8). A sparse polynomial is indexed by powers of w.
def add(a, b):
    return {j: s for j in set(a) | set(b) if (s := a.get(j, 0) + b.get(j, 0))}

def times(a, b):
    c = {}
    for j, x in a.items():
        for k, y in b.items():
            i = (j+k) % 8
            c[i] = c.get(i, 0) + (-1)**((j+k)//8) * x*y
    return {j:v for j,v in c.items() if v}

def cosine(k):
    a = Fraction(1,2)
    j,k = k%16,(-k)%16
    return add({j%8:a*(-1)**(j//8)}, {k%8:a*(-1)**(k//8)})

rt2 = times({0:2}, cosine(2))
# These hex constants identify the algebraic numbers in the mathematical algorithm.
# Some intermediates were rounded more than once by the coefficient precomputation.
constants = {
    "0x1.0000000000000p+0": {0:1},
    "0x1.0000000000000p+1": {0:2},
    "0x1.1d7f23c6f1bcfp+1": times(cosine(1), add({0:1}, rt2)),
    "0x1.2bec333018867p+0": add({0:4}, times({0:-2},rt2)),
    "0x1.6a09e667f3bccp+1": times({0:2},rt2),
    "0x1.6a09e667f3bcdp+0": rt2,
    "0x1.6a09e667f3bcdp-1": cosine(2),
    "0x1.87de2a6aea963p-2": cosine(3),
    "0x1.d906bcf328d46p-1": cosine(1),
    "0x1.a827999fcef33p-2": add(rt2,{0:-1}),
    "0x1.a827999fcef33p-1": times({0:2},add(rt2,{0:-1})),
}

def validate(n, scaled=False):
    if scaled:
        assert n==8
        section = program.split('inline A<8> scaled8(')[1].split('\n}')[0]
        assert 'else{d[p]=z.r;tab.t[p]=z.i/z.r;}' in program
        assert 'if(p==4){tab.t[0]=z.r;tab.t[4]=z.i;}' in program
        factors = {int(i):(constants[c],int(a),int(b))
                   for i,c,a,b in re.findall(r'tab\.f\[(\d+)\]=(0x[^*]+)\*d\[(\d+)\]/d\[(\d+)\];',program)}
        assert len(factors)==12
        for size in (128,1024):
            # cos(2 pi p k / size) vanishes iff 4pk mod 2*size == size.
            assert all((4*p*k)%(2*size)!=size for p in (1,2,3,5,6,7) for k in range(size//8))
        count = [0,2,14]
    else:
        section = program.split(f'if constexpr (N=={n}) {{')[1].split('\n  }')[0]
        count = [0,0,0]
    lines = section.splitlines()
    scale = {}
    for p in range(n):
        # Rows represent the inputs after the twiddles. Scale index 0 means 1.
        a,b = 2*p+1,2*p+2
        scale[a]=scale[b]=p if scaled and p!=4 else 0
        z=('z' if scaled else 'y')+str(p)
        assert f'    const Z {z}=read({p});' in lines
        if scaled and p:
            f='*tab.t[0]' if p==4 else ''
            real=f'vfmsq_f64({z}.r{f},{z}.i,tab.t[{p}])'
            imag=f'vfmaq_f64({z}.i{f},{z}.r,tab.t[{p}])'
        else:
            real,imag=z+'.r',z+'.i'
        assert f'    const V x{a}={real},x{b}={imag};' in lines

    return validate_trace(n, section, factors if scaled else {}, scale, count,
                          f'{"scaled" if scaled else "bridge"}{n}')

def validate_trace(n, section, factors, scale, count, name):
    rows = {i:{i:{0:1}} for i in range(1,2*n+1)}
    for line in section.splitlines():
        found = re.fullmatch(r'    const V x(\d+)=(.*);',line)
        if not found or int(found[1])<=2*n:continue
        dst,expr = int(found[1]),found[2]
        assert dst==len(rows)+1
        simple = re.fullmatch(r'(-?)x(\d+)([+-])x(\d+)',expr)
        if simple:
            minus,i,op,j=simple.groups()
            coeff={0:1}
            ratio=None
            count[0]+=1
        else:
            op,minus,i,j,c=re.fullmatch(r'vfm([as])q(?:_n)?_f64\((-?)x(\d+),x(\d+),(.*)\)',expr).groups()
            if c.startswith('tab.'):
                coeff,num,den=factors[int(re.fullmatch(r'tab\.f\[(\d+)\]',c)[1])]
                ratio=(num,den)
            else:
                coeff=constants[c]
                ratio=None
            count[2]+=1
        i,j=int(i),int(j)
        # d_dst*x'_dst = +/- d_i*x'_i +/- coeff*d_j*x'_j.
        assert ratio==((scale[j],scale[i]) if scale[j]!=scale[i] else None)
        scale[dst]=scale[i]
        r={k:times({0:-1 if minus else 1},v) for k,v in rows[i].items()}
        for k,v in rows[j].items():
            s=times({0:-1 if op in ('s','-') else 1},coeff)
            r[k]=add(r.get(k,{}),times(s,v))
        rows[dst]={k:v for k,v in r.items() if v}

    out = re.findall(r'Z\{x(\d+),x(\d+)\}',section)
    assert len(out)==n
    for k,pair in enumerate(out):
        for ri,y in enumerate(map(int,pair)):
            assert scale[y]==0
            for p in range(n):
                for iq in range(2):
                    angle=16//n*p*k+4*iq-4*ri
                    assert rows[y].get(2*p+1+iq,{})==cosine(angle)
    print(name,*count,sum(count),sum(count)+count[2],sep=',')
    return count

def check_plain16():
    """Expand each plain kernel over Q[w] and count each executed scalar gate."""
    source = ''.join(Path(__file__).with_name('plan.hpp').read_text().split())
    # Bind the reconstruction to the compile-time branches in tiled::plain.
    for fragment in (
        'auto p=add(a,c),q=add(b,d),u=sub(a,c),v=sub(b,d);',
        'return {add(p,q),Z{u.r-v.i,u.i+v.r},sub(p,q),Z{u.r+v.i,u.i-v.r}};',
        'b[K]=local_phase<K,8>(b[K]),y[K]=add(a[K],b[K]),y[K+4]=sub(a[K],b[K])',
        'auto t=local_phase<K,N>(b[K]),u=local_phase<3*K,N>(c[K]);',
        'auto p=add(t,u),q=sub(t,u),h=a[K+N/4];',
        'y[K]=add(a[K],p);y[K+N/2]=sub(a[K],p);',
        'y[K+N/4]={h.r-q.i,h.i+q.r};y[K+3*N/4]={h.r+q.i,h.i-q.r};',
        'if constexpr(K==N/8)return {(x.r-x.i)*t,(x.r+x.i)*t};',
        'return {vfmsq_f64(z.r*c.r,z.i,c.i),vfmaq_f64(z.i*c.r,z.r,c.i)};',
    ):
        assert ''.join(fragment.split()) in source,fragment

    def plus(x,y):
        count[0]+=2
        return add(x,y)
    def sub(x,y):
        return plus(x,times({0:-1},y))
    def phase(x,k,n):
        # Quarter turns are signed permutations. A diagonal rotation uses
        # two adds and two multiplies. Other rotations use two mul and two FMA.
        j=(k*16//n)%16
        if j%4:
            count[1]+=2
            count[0 if j%4==2 else 2]+=2
        return times(x,{j%8:(-1)**(j//8)})
    def plain(x):
        if len(x)==4:
            a,b,c,d=x
            p,q,u,v=plus(a,c),plus(b,d),sub(a,c),phase(sub(b,d),1,4)
            return [plus(p,q),plus(u,v),sub(p,q),sub(u,v)]
        a=plain(x[::2])
        if len(x)==8:
            # The four rotated values are shared between both output halves.
            b=[phase(z,k,8) for k,z in enumerate(plain(x[1::2]))]
            return [fn(a[k],b[k]) for fn in (plus,sub) for k in range(4)]
        b,c=plain(x[1::4]),plain(x[3::4])
        y=[None]*16
        for k in range(4):
            t,u=phase(b[k],k,16),phase(c[k],3*k,16)
            p,v=plus(t,u),phase(sub(t,u),1,4)
            y[k],y[k+8]=plus(a[k],p),sub(a[k],p)
            y[k+4],y[k+12]=plus(a[k+4],v),sub(a[k+4],v)
        return y

    table={}
    for n in (4,8,16):
        for i in range(n):
            count=[0,0,0]
            y=plain([{0:1} if j==i else {} for j in range(n)])
            assert table.setdefault(n,tuple(count))==tuple(count)
            for j,actual in enumerate(y):
                k=i*j*(16//n)
                assert actual=={k%8:(-1)**(k//8)}
    return table

def check_ct():
    for x in range(1024):
        p,q,j=x%8,x//8%8,x//64
        for y in range(1024):
            s,t,u=y%16,y//16%8,y//128
            # Written in units of 2*pi/1024.
            e=64*j*s+8*q*s+128*q*t+p*(s+16*t)+128*p*u
            assert (e-x*y)%1024==0

if __name__=="__main__":
    print("kernel,add,mul,fma,ops,flops")
    validate(8)
    pure=validate(16)
    second=validate(8,True)
    check_ct()
    plain=check_plain16()
    for name,first in [('Fast1024',plain[16]),('AllBridge1024',pure)]:
        c=[64*a+256*b for a,b in zip(first,second)]
        print(name,*c,sum(c),sum(c)+c[2],sep=',')
