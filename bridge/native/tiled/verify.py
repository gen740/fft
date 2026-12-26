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
    """Exact reimplementation of the ordinary complex-linear inner transform."""
    def sub(x,y):
        return add(x,times({0:-1},y))
    def phase(x,k,n):
        j=(k*16//n)%16
        return times(x,{j%8:(-1)**(j//8)})
    def four(a,b,c,d):
        p,q,u,v=add(a,c),add(b,d),sub(a,c),phase(sub(b,d),1,4)
        return [add(p,q),add(u,v),sub(p,q),sub(u,v)]
    def eight(x):
        a,b=four(*x[::2]),four(*x[1::2])
        return [fn(a[k],phase(b[k],k,8)) for fn in (add,sub) for k in range(4)]
    for i in range(16):
        x=[{0:1} if j==i else {} for j in range(16)]
        a,b,c=eight(x[::2]),four(*x[1::4]),four(*x[3::4])
        y=[None]*16
        for k in range(4):
            t,u=phase(b[k],k,16),phase(c[k],3*k,16)
            p,v=add(t,u),phase(sub(t,u),1,4)
            y[k],y[k+8]=add(a[k],p),sub(a[k],p)
            y[k+4],y[k+12]=add(a[k+4],v),sub(a[k+4],v)
        for j,actual in enumerate(y):
            assert actual=={(i*j)%8:(-1)**(i*j//8)}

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
    check_plain16()
    # plain16 = plain8 + 2 plain4 + 32 adds + 2 diagonal and 4 generic rotations.
    # plain8 = 2 plain4 + 16 adds + 2 diagonal rotations.
    for name,first in [('Fast1024',[120,16,8]),('AllBridge1024',pure)]:
        c=[64*a+256*b for a,b in zip(first,second)]
        print(name,*c,sum(c),sum(c)+c[2],sep=',')
