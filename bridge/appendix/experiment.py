#!/usr/bin/env python3
"""Mixed-radix and arbitrary-size split-radix arithmetic gates; no learned rules."""
from pathlib import Path
from functools import lru_cache
from dataclasses import dataclass
import math, sys, io, csv, argparse, subprocess, tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from run import circuit
from diamond import Network
from diamond_emit import Emit
from collections import Counter

@lru_cache(maxsize=1)
def reflect_stream(n):
    # Reuse the same power-of-two program in all odd-factor columns.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    try:
        from reflect import plan
        return plan(n, policy="short").slp
    finally:
        sys.path.pop(0)


def factors(n):
    s=[]
    i=2
    while i*i<=n:
        if n%i==0:
            s.append(i)
            while n%i==0:n//=i
        i+=1
    return s+([n] if n>1 else [])

def prime_root(L,base):
    for p in range(((base+L-1)//L)*L+1,base+1000000,L):
        if p%2==0 or any(p%d==0 for d in range(3,math.isqrt(p)+1,2)):continue
        q=factors(p-1)
        g=next(g for g in range(2,100) if all(pow(g,(p-1)//z,p)!=1 for z in q))
        w=pow(g,(p-1)//L,p)
        assert pow(w,L,p)==1 and all(pow(w,L//z,p)!=1 for z in factors(L))
        return p,w
    raise RuntimeError('prime not found')

@dataclass(frozen=True)
class K:
    v:float
    m:tuple
    def __neg__(self):return K(-self.v,tuple((-a)%p for a,p in zip(self.m,PRIMES)))
    def __add__(self,o):return K(self.v+o.v,tuple((a+b)%p for a,b,p in zip(self.m,o.m,PRIMES)))
    def __sub__(self,o):return self+-o
    def __mul__(self,o):return K(self.v*o.v,tuple(a*b%p for a,b,p in zip(self.m,o.m,PRIMES)))
    def __truediv__(self,o):
        assert o.v!=0 and all(o.m)
        return K(self.v/o.v,tuple(a*pow(b,-1,p)%p for a,b,p in zip(self.m,o.m,PRIMES)))
    def power(self,e):
        if e<0:return ONE/self.power(-e)
        a=ONE
        for _ in range(e):a=a*self
        return a

def k(v):return K(float(v),tuple(v%p for p in PRIMES))
def setup(n):
    global L,PRIMES,ROOTS,ONE,ZERO,TWO
    L=math.lcm(4*n,8)
    a,b=prime_root(L,700000000),prime_root(L,900000000)
    PRIMES=(a[0],b[0]);ROOTS=(a[1],b[1])
    ONE,ZERO,TWO=k(1),k(0),k(2)
    phase.cache_clear()
    return a,b

@lru_cache(None)
def phase(n,j):
    assert L%n==0
    j%=n
    e=j*(L//n)
    angle=2*math.pi*j/n
    co=math.cos(angle);si=math.sin(angle)
    if e==0:co,si=1.,0.
    elif e==L//4:co,si=0.,1.
    elif e==L//2:co,si=-1.,0.
    elif e==3*L//4:co,si=0.,-1.
    c=[];s=[]
    for p,w in zip(PRIMES,ROOTS):
        t=pow(w,e,p);u=pow(t,-1,p);i=pow(w,L//4,p)
        c.append((t+u)*pow(2,-1,p)%p)
        s.append((t-u)*pow(2*i,-1,p)%p)
    return K(co,tuple(c)),K(si,tuple(s))

def const(a):
    sqrt2=TWO*phase(8,1)[0]
    w=sqrt2.power(a[0])
    for j,m in zip(a[1::2],a[2::2]):
        w=w*phase(1<<abs(m),j)[0].power(1 if m>0 else -1)
    return w

@dataclass(frozen=True)
class W:
    i:int
    scale:K
    def __neg__(self):return W(-self.i,self.scale)

class Pair:
    """Lazy unscaled butterfly outputs u ± v, where v may carry a scale."""
    def __init__(self,dag,u,v):self.dag=dag;self.u=u;self.v=v;self.cache={}
    def get(self,side):
        if side not in self.cache:self.cache[side]=self.dag.f(self.u,self.v,ONE if side==0 else -ONE)
        return self.cache[side]

@dataclass(frozen=True)
class Ref:
    pair:Pair
    side:int
    def get(self):return self.pair.get(self.side)

def materialize(q):
    return tuple(w.get() if isinstance(w,Ref) else w for w in q)

class DAG:
    def __init__(self,n):self.n=n;self.ops=[];self.counts=Counter()
    def emit(self,a,b,c):
        # signed scalar wire references; 0 is the literal zero
        if c.m==ZERO.m:
            assert abs(c.v)<1e-12
            return a
        if b==0:return a
        if a==0 and c.m in (ONE.m,(-ONE).m):
            assert abs(abs(c.v)-1)<1e-10
            return b if c.m==ONE.m else -b
        self.ops.append((a,b,c))
        self.counts['mul' if a==0 else 'add' if c.m in (ONE.m,(-ONE).m) else 'fma']+=1
        return 2*self.n+len(self.ops)
    def f(self,a,b,c=None):
        if c is None:c=ONE
        # Physical gate a + c*(scale_b/scale_a)*b; logical scale follows a.
        return W(self.emit(a.i,b.i,c*b.scale/a.scale),a.scale)
    def norm(self,a):return W(self.emit(0,a.i,a.scale),ONE)
    def add(self,a,b,c=None):return tuple(self.f(x,y,c) for x,y in zip(a,b))
    def sub(self,a,b):return self.add(a,b,-ONE)
    def normalize(self,q):return tuple(self.norm(x) for x in q)
    def ji(self,a):return (-a[1],a[0])
    def scale(self,a,c):return tuple(W(x.i,x.scale*c) for x in a)
    def rotate(self,a,n,j):
        """Exact rotation, scale of residual cos chosen independently of input.
        Quadrant permutation is free. Each general angle needs two FMAs."""
        j%=n;q=(8*j+n)//(2*n);r=4*j-q*n
        if r:
            c,s=phase(4*n,r);t=s/c
            x,y=self.normalize(a)
            b=self.scale((self.f(x,y,-t),self.f(y,x,t)),c)
        else:b=a
        for _ in range(q%4):b=self.ji(b)
        return b
    def small(self,x):
        n=len(x)
        if n==1:return x
        if n==2:return [self.add(*x),self.sub(*x)]
        if n==3:
            a,b=self.add(x[1],x[2]),self.sub(x[1],x[2])
            e=self.add(x[0],a,-ONE/TWO)
            o=self.ji(b);c=phase(3,1)[1]
            return [self.add(x[0],a),self.add(e,o,c),self.add(e,o,-c)]
        assert n==5
        a,b=self.add(x[1],x[4]),self.sub(x[1],x[4])
        c,d=self.add(x[2],x[3]),self.sub(x[2],x[3])
        u=self.add(a,c);v=self.sub(a,c)
        co1,s1=phase(5,1);co2,s2=phase(5,2)
        m=self.add(x[0],u,-ONE/k(4))
        e1=self.add(m,v,(co1-co2)/TWO);e2=self.add(m,v,(co2-co1)/TWO)
        # Two odd components normalized by sin(2pi/5).
        o1=self.ji(self.add(b,d,s2/s1))
        o2=self.ji(self.add(d,b,-s2/s1))
        return [self.add(x[0],u),self.add(e1,o1,s1),self.add(e2,o2,-s1),
                self.add(e2,o2,s1),self.add(e1,o1,-s1)]
    def odd(self,x):
        n=len(x)
        if n<=5:return [self.normalize(y) for y in self.small(x)]
        q=3 if n%3==0 else 5
        assert n%q==0
        m=n//q
        branches=[self.odd(x[j::q]) for j in range(q)]
        out=[None]*n
        for k0 in range(m):
            y=[self.rotate(branches[j][k0],n,j*k0) for j in range(q)]
            out[k0::m]=[self.normalize(z) for z in self.small(y)]
        return out
    def split(self,x,fused=False,guard=0):
        n=len(x)
        if n%2:return self.odd(x)
        if n==2:return self.small(x)
        if n%4:
            a=self.split(x[::2],fused,guard);b=self.split(x[1::2],fused,guard)
            u=[];v=[]
            for j,(aa,bb) in enumerate(zip(a,b)):
                t=self.rotate(bb,n,j)
                u.append(self.add(aa,t));v.append(self.sub(aa,t))
            return u+v
        r=n//4
        ev=self.split(x[::2],fused,guard)
        d=self.split(x[1::4],fused,guard)
        g=self.split([x[-1]]+x[3:-1:4],fused,guard)
        out=[None]*n
        for j in range(r):
            ar,ai=d[j];br,bi=g[j]
            if j==0:
                B,C=self.add(d[j],g[j]),self.sub(d[j],g[j])
                P,Q=B,self.ji(C)
            else:
                co,si=phase(n,j)
                lower=8*j<=n
                c,t=(co,si/co) if lower else (si,co/si)
                # Both odd-branch outputs are unscaled, so the pair H has aligned weights.
                # Use the explicit new seven-gate H-to-R identity at every nonsingular angle.
                apply=fused and abs(t.v)>=guard
                if apply:
                    B=self.add(d[j],g[j])
                    A,J=B
                    if lower:
                        S=self.f(A,J,-t)
                        p=self.f(S,bi,TWO*t)
                        q=self.f(S,br,-TWO)
                        qr=self.f(p,A,-(ONE+t*t))
                        mpi=self.f(-q,J,-(t+ONE/t))
                        P=(W(p.i,c),W(-mpi.i,c*t))
                        Q=(W(qr.i,c/t),W(q.i,c))
                    else:
                        S=self.f(-A,J,-t)
                        p=self.f(S,bi,TWO*t)
                        q=self.f(S,br,TWO)
                        pr=self.f(p,A,ONE+t*t)
                        qi=self.f(-q,J,-(t+ONE/t))
                        P=(W(pr.i,c/t),W(-q.i,c))
                        Q=(W(p.i,c),W(qi.i,c*t))
                    self.counts['fusions']+=1
                else:
                    B,C=self.add(d[j],g[j]),self.sub(d[j],g[j])
                    xr,yr=B[0],-C[1]
                    xi,yi=B[1],C[0]
                    if lower:P=(self.f(xr,yr,t),self.f(xi,yi,t));Q=(self.f(yr,xr,-t),self.f(yi,xi,-t))
                    else:P=(self.f(yr,xr,t),self.f(yi,xi,t));Q=(self.f(-xr,yr,t),self.f(-xi,yi,t))
                    P,Q=self.scale(P,c),self.scale(Q,c)
            out[j]=self.add(ev[j],P)
            out[j+2*r]=self.sub(ev[j],P)
            out[j+r]=self.add(ev[j+r],Q)
            out[j+3*r]=self.sub(ev[j+r],Q)
        assert all(z.scale.m==ONE.m for row in out for z in row)
        return out
    def lazy_pair(self,a,b):
        pp=[Pair(self,u,v) for u,v in zip(a,b)]
        return tuple(Ref(p,0) for p in pp),tuple(Ref(p,1) for p in pp)

    def deep(self,x,guard=0):
        """Fuse child butterflies into late Walsh, then H into paired rotations.
        Odd-length leaves need no resource orientation; all even children expose pairs."""
        n=len(x)
        if n%2:return self.odd(x)
        if n==2:return list(self.lazy_pair(*x))
        if n%4:
            a=self.deep(x[::2],guard);b=self.deep(x[1::2],guard)
            pu=[];pv=[]
            for j,(aa,bb) in enumerate(zip(a,b)):
                u,v=self.lazy_pair(materialize(aa),self.rotate(materialize(bb),n,j))
                pu.append(u);pv.append(v)
            return pu+pv
        r=n//4
        ev=self.deep(x[::2],guard)
        d=self.deep(x[1::4],guard)
        g=self.deep([x[-1]]+x[3:-1:4],guard)
        H=[None]*r;kept=[None]*r;which=[None]*r
        if r%2==0:
            # D[k]+G[k], D[k+r/2]+G[k+r/2] share one temporary.
            # Keep D[k] and G[k+r/2], never emit the other child ports.
            for j in range(r//2):
                jj=j+r//2
                for lane in range(2):
                    dp,dm=d[j][lane],d[jj][lane]
                    gp,gm=g[j][lane],g[jj][lane]
                    assert (dp.side,dm.side,gp.side,gm.side)==(0,1,0,1) and dp.pair is dm.pair and gp.pair is gm.pair
                    U,V=dp.get(),gm.get()
                    S=self.f(U,V)
                    Bu=self.f(S,gp.pair.v,TWO)
                    Bv=self.f(S,dp.pair.v,-TWO)
                    for i,B,keep,side in ((j,Bu,U,'D'),(jj,Bv,V,'G')):
                        if lane==0:H[i]=[B];kept[i]=[keep];which[i]=side
                        else:H[i].append(B);kept[i].append(keep)
                    self.counts['child_fusions']+=1
        else:
            for j in range(r):
                D,G=materialize(d[j]),materialize(g[j])
                H[j]=self.add(D,G);kept[j]=G;which[j]='G'
        out=[None]*n
        for j in range(r):
            A,J=H[j];cr,ci=kept[j];haveD=which[j]=='D'
            if j==0:
                C=tuple(self.f(-B,K,TWO) if haveD else self.f(B,K,-TWO)
                        for B,K in zip(H[j],kept[j]))
                P,Q=H[j],self.ji(C)
            else:
                co,si=phase(n,j);lower=8*j<=n;c,t=(co,si/co) if lower else (si,co/si)
                if abs(t.v)>=guard:
                    if lower:
                        if haveD:
                            S=self.f(A,J,t);p=self.f(S,ci,-TWO*t);q=self.f(-S,cr,TWO)
                        else:
                            S=self.f(A,J,-t);p=self.f(S,ci,TWO*t);q=self.f(S,cr,-TWO)
                        qr=self.f(p,A,-(ONE+t*t));mpi=self.f(-q,J,-(t+ONE/t))
                        P=(W(p.i,c),W(-mpi.i,c*t));Q=(W(qr.i,c/t),W(q.i,c))
                    else:
                        if haveD:
                            S=self.f(-A,J,t);p=self.f(S,ci,-TWO*t);q=self.f(-S,cr,-TWO)
                        else:
                            S=self.f(-A,J,-t);p=self.f(S,ci,TWO*t);q=self.f(S,cr,TWO)
                        pr=self.f(p,A,ONE+t*t);qi=self.f(-q,J,-(t+ONE/t))
                        P=(W(pr.i,c/t),W(-q.i,c));Q=(W(p.i,c),W(qi.i,c*t))
                    self.counts['fusions']+=1
                else:
                    B=H[j]
                    C=tuple(self.f(-B,K,TWO) if haveD else self.f(B,K,-TWO)
                            for B,K in zip(B,kept[j]))
                    xr,yr=B[0],-C[1];xi,yi=B[1],C[0]
                    if lower:P=(self.f(xr,yr,t),self.f(xi,yi,t));Q=(self.f(yr,xr,-t),self.f(yi,xi,-t))
                    else:P=(self.f(yr,xr,t),self.f(yi,xi,t));Q=(self.f(-xr,yr,t),self.f(-xi,yi,t))
                    P,Q=self.scale(P,c),self.scale(Q,c)
            out[j],out[j+2*r]=self.lazy_pair(materialize(ev[j]),P)
            out[j+r],out[j+3*r]=self.lazy_pair(materialize(ev[j+r]),Q)
        return out

    def pow2(self,x,kernel):
        m=len(x).bit_length()-1
        f=io.StringIO()
        if kernel == "reflect":f.write(reflect_stream(len(x)))
        elif kernel == "bridge":circuit(m,f,False)
        elif kernel == "walsh":Emit(Network(m,rot=True,tree=True),out=f).build()
        else:raise ValueError(kernel)
        lines=f.getvalue().splitlines()
        assert lines[0].split()==['ABFMA','3',str(len(x)),'complex']
        c=[ONE];w=[W(0,ONE)]+[v for row in x for v in row];out=[]
        def read(k):return w[k] if k>=0 else -w[-k]
        for line in lines[1:]:
            tag,*a=line.split();a=list(map(int,a))
            if tag=='C':c.append(const(a))
            elif tag=='D':c.append(c[a[0]]+c[a[1]])
            elif tag=='F':w.append(self.f(read(a[0]),read(a[1]),c[a[2]]))
            elif tag=='Y':out.append(tuple(self.norm(read(i)) for i in a))
            else:raise ValueError(tag)
        return out
    def good_thomas(self,x,kernel="walsh"):
        """Coprime prime-factor algorithm: CRT input/output permutations, no twiddles."""
        n=len(x);a=n&-n;b=n//a
        ai=pow(a,-1,b) if b>1 else 0
        bi=pow(b,-1,a) if a>1 else 0
        rows=[self.odd([x[(i*b*bi+j*a*ai)%n] for j in range(b)]) for i in range(a)]
        out=[None]*n
        for v in range(b):
            y=self.pow2([row[v] for row in rows],kernel)
            for u,entry in enumerate(y):
                k=(u*b+v*a)%n
                assert out[k] is None
                out[k]=entry
        assert all(y is not None for y in out)
        return out

    def mixed(self,x,new=False,absorb=False):
        n=len(x);q=n&-n;m=n//q
        a=[self.odd(x[j::q]) for j in range(q)]
        out=[None]*n
        for k0 in range(m):
            y=[self.rotate(a[j][k0],n,j*k0) for j in range(q)]
            if not absorb:y=[self.normalize(k) for k in y]
            out[k0::m]=self.pow2(y,"bridge" if new else "walsh")
        return out

def write_circuit(path,n,mode):
    pp=setup(n);dag=DAG(n)
    x=[(W(2*j+1,ONE),W(2*j+2,ONE)) for j in range(n)]
    if mode in ('deep','deep_guarded'):
        out=[materialize(row) for row in dag.deep(x,.10 if mode=='deep_guarded' else 0.)]
    elif mode in ('split','fused','guarded'):
        out=dag.split(x,mode!='split',.10 if mode=='guarded' else 0.)
    elif mode.startswith('pfa_'):
        kernels = {'pfa_old': 'walsh', 'pfa_new': 'bridge', 'pfa_reflect': 'reflect'}
        out = dag.good_thomas(x, kernels[mode])
    else:out=dag.mixed(x,'new' in mode,'absorb' in mode)
    out=[w.i for row in out for w in dag.normalize(row)]
    counts=dag.counts
    with path.open('w') as f:
        print(n,L,*PRIMES,*ROOTS,len(dag.ops),file=f)
        print(*out,file=f)
        for a,b,c in dag.ops:print(a,b,c.v.hex(),*c.m,file=f)
    return counts,len(dag.ops)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('n',nargs='+',type=int);p.add_argument('--quick',action='store_true')
    p.add_argument('--modes',nargs='+');p.add_argument('--out',type=Path,default=Path(__file__).parent/'results.csv');a=p.parse_args()
    modes=a.modes or ('split','fused','deep','deep_guarded','ct_old_absorb','ct_new_absorb','pfa_old','pfa_new')
    with tempfile.TemporaryDirectory() as d,a.out.open('w') as f:
        tmp=Path(d);exe=tmp/'verify';source=Path(__file__).with_name('verify.cpp')
        subprocess.run(['clang++','-O3','-std=c++20','-ffp-contract=off',str(source),'-o',str(exe)],check=True)
        print('n,mode,add,mul,fma,flaps,rotation_fusions,child_fusions,max_basis_error,max_rel_l2,modular_entries',file=f,flush=True)
        for n in a.n:
            for mode in modes:
                counts,cost=write_circuit(tmp/'gates',n,mode)
                out=subprocess.check_output([str(exe),str(tmp/'gates'),*(['quick'] if a.quick else [])],text=True).strip()
                row=f"{n},{mode},{counts['add']},{counts['mul']},{counts['fma']},{cost},{counts['fusions']},{counts['child_fusions']},{out}"
                print(row,flush=True);print(row,file=f,flush=True)
