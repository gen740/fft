"""Decompose a complex FFT into scalar butterfly pairs, preserving topology."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import argparse

from program import ONE, cosine, times, inverse


@dataclass(slots=True)
class Cell:
    x:int
    y:int
    c:tuple
    turn:int       # 0=sum/difference, 1=forward rotation, 2=late rotation
    tag:str


@dataclass(slots=True)
class D:
    a:int
    b:int
    u:int
    v:int


class Network:
    def __init__(self,m,proof=False,rot=False,tree=False):
        self.m=m
        self.n=1<<m
        self.base=2*self.n
        self.rot=rot
        self.real=False
        self.neg=set()
        self.cells=[]
        self.special=[]
        self.marks={} if proof else None
        self.ports=[(2*j+1,2*j+2) for j in range(self.n)]
        self.outputs=self.branch(self.ports,self.n)
        self.connect()
        self.trees(tree)

    def trees(self,tree):
        self.eight={}
        self.skip=set()
        if tree:
            for ids,x,y in self.special:
                tails=[j for j in ids[-4:] if self.down[j]>=0]
                if len(tails)==2:
                    # The E merge crosses real/imaginary lanes. Match
                    # each retained sum with a sum and each difference
                    # with a difference.
                    if not self.real and ids[0]&1:tails.reverse()
                    self.eight[ids[0]]=(x,y,tails)
                    self.skip.update(ids[1:])
        self.extra=len(self.eight)

    def emit_tree(self,p,block):
        from diamond_real import Real
        Real.emit_tree(self,p,block)

    def connect(self):
        self.edges=[None]*(self.base+1+2*len(self.cells))
        for i,c in enumerate(self.cells):
            for r,w in enumerate((c.x,c.y)):
                assert self.edges[abs(w)] is None
                self.edges[abs(w)]=i,r,w<0
        for a,b in self.outputs:
            for v in (a,b):
                if not v:
                    assert self.real
                    continue
                if self.real:v=abs(v)
                assert v>0 and self.edges[v] is None
                self.edges[v]=-1,0,0
        assert all(q is not None for q in self.edges[1:])
        self.find()
        del self.edges

    def mark(self,tag,values):
        if self.marks is not None:
            assert len(self.cells) not in self.marks
            self.marks[len(self.cells)]=tag,values

    def append(self,x,y,c=ONE,turn=0,tag="W"):
        self.cells.append(Cell(x,y,c,turn,tag))
        i=self.base+2*len(self.cells)
        return i-1,i

    def butterfly(self,x,y,c=ONE,turn=0,tag="W"):
        a,b=self.append(x[0],y[0],c,turn,tag)
        d,e=self.append(x[1],y[1],c,turn,tag)
        return (a,d),(b,e)

    def leaf(self,x):
        y=x.copy()
        d=len(y).bit_length()-1
        start=len(self.cells)
        for j in range(d):
            s=1<<j
            for i in range(len(y)):
                if not i&s:
                    y[i],y[i+s]=self.butterfly(y[i],y[i+s])
        if d==3:
            for lane in (0,1):
                self.special.append((list(range(start+lane,len(self.cells),2)),
                                     [p[lane] for p in x],[p[lane] for p in y]))
        self.mark("W",y)
        return y

    def branch(self,x,n):
        if n<=2:
            return self.leaf(x)
        r=n//4
        g=len(x)//n
        even=self.branch(x[::2],2*r)
        odd=[]
        for j in range(0,len(x),n):
            odd.extend(x[j+1:j+n:4])
            odd.append(x[j+n-1])
            odd.extend(x[j+3:j+n-1:4])
        bc=self.branch(odd,r)
        y=[None]*len(x)
        for k in range(r):
            m=n.bit_length()-1
            c=cosine(m,min(k,r-k))
            v=times(cosine(m,max(k,r-k)),inverse(c)) if k else ONE
            for j in range(g):
                a=2*j*r+k
                B,C=bc[a],bc[a+r]
                Z=(-C[1],C[0])
                if not k:
                    P,Q=B,Z
                elif 2*k==r:
                    P,D=self.butterfly(B,Z,tag="E")
                    Q=(-D[0],-D[1])
                else:
                    P,Q=self.butterfly(B,Z,v,1 if 2*k<r else 2,"R")
                b=j*n+k
                y[b],y[b+2*r]=self.butterfly(even[a],P,c,tag="U")
                y[b+r],y[b+3*r]=self.butterfly(even[a+r],Q,c,tag="V")
                self.mark("T",[y[b+i*r] for i in range(4)])
        return y

    def wire(self,i,k):
        return self.base+2*i+1+k

    def pred(self,w):
        return (abs(w)-self.base-1)//2

    def port(self,w):
        return (abs(w)-self.base-1)%2

    def find(self):
        self.down=[-1]*len(self.cells)
        self.up=[-1]*len(self.cells)
        self.links=[]
        for u,t in enumerate(self.cells):
            if t.turn and (not self.rot or t.turn!=1):continue
            a,b=self.pred(t.x),self.pred(t.y)
            if min(a,b)<0 or a==b or self.cells[a].turn or self.cells[b].turn:
                continue
            sa=self.wire(a,1-self.port(t.x))
            sb=self.wire(b,1-self.port(t.y))
            v,k,_=self.edges[sa]
            if v<=u or self.edges[sb][0]!=v:continue
            h=self.cells[v]
            if h.turn!=2*t.turn or h.c!=t.c or k!=0:continue
            assert abs(h.y)==sb
            w=len(self.links)
            assert self.down[a]==self.down[b]==self.up[u]==self.up[v]==-1
            self.down[a]=self.down[b]=self.up[u]=self.up[v]=w
            self.links.append(D(a,b,u,v))

    def profile(self):
        hist=Counter()
        for d in self.links:
            key="".join(self.cells[i].tag for i in (d.a,d.b,d.u,d.v))
            hist[key]+=1
        chain=Counter((int(self.up[d.a]>=0)+int(self.up[d.b]>=0),
                       int(self.down[d.u]>=0)+int(self.down[d.v]>=0)) for d in self.links)
        external=Counter()
        for nodes,_,_ in self.special:
            external[sum(self.down[j]>=0 for j in nodes[-4:])]+=1
        from fused import count
        print(self.n,count(self.m,self.real),2*len(self.cells)-len(self.links),
              dict(hist),dict(external),dict(chain),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="+")
    p.add_argument("--rot",action="store_true")
    args=p.parse_args()
    for m in args.m:
        Network(m,rot=args.rot).profile()
