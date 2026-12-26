"""Retain one port per butterfly. Use the learned four-bit table or an explicit action file."""
from array import array
from pathlib import Path
import argparse
import sys

from diamond import Network,ONE,times,inverse
from program import numerical
from fused import Fused,TWO


def count(m,rot=False,real=False,tree=False):
    if real:
        if m<3:return (0,2,6)[m]
        return ((15*m-23)*(1<<m)+2*(27+(-1)**m))//12-(max(0,3*m-14) if tree else 0)
    if m<3:return (0,4,16)[m]
    n=1<<m
    return 6+(10*m-9)*n//4-((n//2+(-1)**m-3)//3 if rot else 0)-(2*max(0,m-4) if tree else 0)


def phase(n,d):
    x=n.cells[d.u]
    return n.port(x.x),1-n.port(x.y)


def sparse(n,d):
    # A missing attachment
    # has second=0. "imag" is the scalar lane at the output of each cell.
    i,j=n.down[d.u],n.down[d.v]
    second_u=i>=0 and n.links[i].b==d.u
    second_v=j>=0 and n.links[j].b==d.v
    z=second_v and second_u==(d.b&1)
    if n.rot and not second_u and not second_v and d.b&1:z=True
    return int(not (d.v&1) and z)


def direct(f,x,y,c,t,k):
    if not t:
        return f(x,-y if k else y,c)
    if t==1:
        return f(y,-x,c) if k else f(x,y,c)
    assert t==2
    return f(-x,y,c) if k else f(y,x,c)


def reference(n,out):
    assert n.marks is not None
    p=Fused(n.m,n.real,out=out,proof=True)
    def signed(w):
        return -w if n.real and abs(w) in n.neg else w
    for i,t in enumerate(n.cells):
        for k in (0,1):
            s=-1 if signed(n.wire(i,k))<0 else 1
            wire=direct(p.scalar,s*signed(t.x),s*signed(t.y),t.c,t.turn,k)
            assert wire==n.wire(i,k)
        if i+1 in n.marks:
            p.mark(*n.marks[i+1])
    for a,b in n.outputs:
        out.write(f"Y {signed(a)} {signed(b)}\n")
    out.write("END\n")


class Emit(Fused):
    def __init__(self,n,q=None,out=None,proof=False,values=None):
        self.g=n
        if proof:
            out.write(f"ABDIAMOND {2 if n.rot else 1}\n")
            reference(n,out)
        if (n.real or n.extra) and out:
            from diamond_real import Signs
            out=Signs(n,out,proof)
            proof=True
        super().__init__(n.m,n.real,out=out if not n.rot else None,proof=proof,values=values)
        if n.rot and out:
            self.dest=out
            out.write(f"ABFMA 3 {n.n} complex\n")
        self.scaled={}
        self.primary=s=bytearray(len(n.cells))
        self.live=ok=bytearray([1])*len(n.links)
        if q is None:
            q=bytearray(len(n.links)) if n.real else [sparse(n,d) for d in n.links]
        assert len(q)==len(n.links)
        for v,d in zip(q,n.links):
            assert v in (0,1)
            a,b=phase(n,d)
            s[d.a]=v^a
            s[d.b]=v^b
        for j,d in enumerate(n.links):
            rot=n.cells[d.u].turn
            if rot:
                assert n.cells[d.v].turn==2 and n.down[d.u]==n.down[d.v]==-1
                s[d.v]=1
            if n.up[d.a]<0 or n.up[d.b]<0:continue
            a,b,u,v=(n.cells[i] for i in (d.a,d.b,d.u,d.v))
            da=s[n.pred(a.x)]^n.port(a.x)
            db=s[n.pred(b.x)]^n.port(b.x)
            if da^db^s[d.u]^s[d.v]^int(u.x*u.y*v.x*v.y<0):
                if rot:ok[j]=0
                elif n.down[d.v]<0:s[d.v]^=1
                elif n.down[d.u]<0:s[d.u]^=1
                else:ok[j]=0
        self.loc=array("i",range(n.base+1))
        self.loc.extend(array("i",[0])*(2*len(n.cells)))
        self.names=[]

    def get(self,w):
        return self.loc[w] if w>=0 else -self.loc[-w]

    def declare(self,c):
        if c not in self.coeff:
            if c[0]=="sum":
                a,b=self.declare(c[1]),self.declare(c[2])
                if self.dest:self.dest.write(f"D {a} {b}\n")
            elif self.dest:
                self.dest.write("C "+str(c[0])+"".join(f" {k} {m}" for k,m in c[1])+"\n")
            self.coeff[c]=len(self.coeff)
        return self.coeff[c]

    def corrected(self,x,y,a,b):
        c=self.declare(("sum",a,b))
        if self.dest:self.dest.write(f"F {x} {y} {c}\n")
        self.fma+=1
        self.size+=1
        if self.data is not None:
            from math import fma
            u=self.data[abs(x)]*(1 if x>0 else -1)
            v=self.data[abs(y)]*(1 if y>0 else -1)
            self.data.append(fma(numerical(a)+numerical(b),v,u))
        return self.size

    def put(self,i,k,v,scale=ONE):
        w=self.g.wire(i,k)
        assert self.loc[w]==0 and v>0
        self.loc[w]=v
        if scale!=ONE:self.scaled[w]=scale
        if self.proof:self.names.extend((w,v))
        if self.proof and self.g.rot:self.names.append(self.declare(scale))

    def has(self,i):
        j=self.g.down[i]
        return j>=0 and self.live[j]

    def emit_pair(self,d):
        n,s,f=self.g,self.primary,self.scalar
        r,q=s[d.a],s[d.b]
        a,b=n.cells[d.a],n.cells[d.b]
        i,j=(d.u,d.v) if n.port(n.cells[d.u].x)==r else (d.v,d.u)
        u,v=n.cells[i],n.cells[j]
        assert n.port(u.y)!=q and n.port(v.y)==q
        h=(-1 if u.turn==2 else 1)*(1 if u.x>0 else -1)
        k=(-1 if v.turn==2 else 1)*(1 if v.x>0 else -1)
        c=u.c
        sigma=h*(-1 if u.y<0 else 1)*(-1 if not u.turn and s[i] else 1)
        tau=k*(-1 if v.y<0 else 1)*(-1 if not v.turn and s[j] else 1)
        X,Y,Z,W=(self.get(t) for t in (a.x,a.y,b.x,b.y))
        for e in (1,-1):
            if (Y if tau==e else X) and (W if sigma==e else Z):break
        else:raise AssertionError((d,"unavailable inputs"))
        A=abs(self.get(u.x))
        B=self.get(v.y)*(1 if v.y>0 else -1)
        assert A>0 and B>0
        mid=f(A,e*B,c)
        t=times(TWO,c)
        if sigma!=e:first=f(h*mid,h*sigma*Z,t)
        else:first=f(h*mid,-h*sigma*(-1)**q*W,times(t,b.c))
        if tau!=e:second=f(-k*mid,k*X,TWO)
        else:second=f(k*mid,-k*(-1)**r*Y,times(TWO,a.c))
        self.put(i,s[i],first)
        self.put(j,s[j],second)
        if u.turn:
            assert not self.has(i) and not self.has(j)
            x=self.get(u.x)*(-1 if u.turn==1 else 1)
            self.put(i,1-s[i],self.corrected(first,x,ONE,times(c,c)),c)
            self.put(j,1-s[j],self.corrected(-second,self.get(v.y),c,inverse(c)),inverse(c))
            return
        if not self.has(i):
            self.put(i,1-s[i],f(-first,self.get(u.x),TWO))
        if not self.has(j):
            self.put(j,1-s[j],f(second,-(-1)**s[j]*self.get(v.y),t))

    def build(self):
        n=self.g
        for i,z in enumerate(n.cells):
            j=n.up[i]
            if i in n.eight:
                n.emit_tree(self,n.eight[i])
            elif i in n.skip:continue
            elif j>=0 and self.live[j]:
                d=n.links[j]
                if i==d.v:continue
                assert i==d.u
                self.emit_pair(d)
            else:
                x,y=self.get(z.x),self.get(z.y)
                assert x and y
                c=z.c
                if abs(z.y) in self.scaled:
                    assert not z.turn and not self.has(i)
                    c=times(c,inverse(self.scaled[abs(z.y)]))
                assert abs(z.x) not in self.scaled
                for k in (0,1):
                    if k==self.primary[i] or not self.has(i):
                        self.put(i,k,direct(self.scalar,x,y,c,z.turn,k))
            if self.proof:
                self.dest.write("P "+" ".join(map(str,self.names))+"\n")
                self.names.clear()
        ans=[(self.get(a),self.get(b)) for a,b in n.outputs]
        assert n.real or all(a>0 and b>0 for a,b in ans)
        assert self.unity+self.fma==2*len(n.cells)-sum(self.live)-n.extra
        if self.dest:
            for a,b in ans:self.dest.write(f"Y {a} {b}\n")
        if self.data is not None:
            def read(i):return self.data[i] if i>0 else -self.data[-i] if i<0 else 0
            return [complex(read(a),read(b)) for a,b in ans]
        return ans


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="+")
    p.add_argument("--proof",action="store_true")
    p.add_argument("--slp",action="store_true")
    p.add_argument("--bits",type=Path)
    p.add_argument("--rot",action="store_true")
    p.add_argument("--real",action="store_true")
    p.add_argument("--tree",action="store_true")
    args=p.parse_args()
    assert not args.tree or not args.bits
    export=args.proof or args.slp
    assert len(args.m)==1 or not (export or args.bits)
    q=list(map(int,args.bits.read_text().strip())) if args.bits else None
    for m in args.m:
        if args.real:
            from diamond_real import Real
            assert not args.rot
            n=Real(m,args.proof,args.tree)
        else:n=Network(m,args.proof,args.rot,args.tree)
        e=Emit(n,q,sys.stdout if export else None,args.proof)
        e.build()
        if not export:
            print(m,len(n.cells),len(n.links),sum(e.live),e.unity,e.fma,e.unity+e.fma,count(m,args.rot,args.real,args.tree),flush=True)
        if q is None:
            assert count(m,args.rot,args.real,args.tree)==e.unity+e.fma
        del e,n
