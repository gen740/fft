"""Conjugate-pair FFT with late Walsh axes and crossed real/imaginary rotations."""
from array import array
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from diamond import Network, D, ONE, cosine, times, inverse
from diamond_emit import Emit, direct, reference, phase, count, sparse
from fused import Fused

class Bridge(Network):
    def __init__(self,m,proof=False,mode='late',early=()):
        self.early=frozenset(early)
        self.mode=mode
        super().__init__(m,proof,True,True)

    def branch(self,x,n):
        if len(x)>n or n.bit_length()-1 in self.early:
            return super().branch(x,n)
        if n==1:return x
        if n<=2:
            return self.leaf(x)
        r=n//4
        e=self.branch(x[::2],2*r)
        p=self.branch(x[1::4],r)
        q=self.branch([x[-1]]+x[3:-1:4],r)
        h=[self.butterfly(a,b,tag='H') for a,b in zip(p,q)]
        self.mark('H',[b for b,d in h]+[d for b,d in h])
        y=[None]*n
        m=n.bit_length()-1
        for k,((br,bi),(dr,di)) in enumerate(h):
            c=cosine(m,min(k,r-k))
            if k==0:
                P,Q=(br,bi),(-di,dr)
            elif 2*k==r:
                pr,mqr=self.append(br,-di,tag='E')
                pi,qi=self.append(dr,bi,tag='E')
                P,Q=(pr,pi),(-mqr,qi)
            else:
                v=times(cosine(m,max(k,r-k)),inverse(c))
                t=1 if 2*k<r else 2
                pr,qr=self.append(br,-di,v,t,'R')
                if self.mode=='straight' or (isinstance(self.mode,set) and m in self.mode):
                    pi,qi=self.append(bi,dr,v,t,'R')
                    P,Q=(pr,pi),(qr,qi)
                else:
                    qi,mpi=self.append(dr,-bi,v,t,'R')
                    P,Q=(pr,-mpi),(qr,qi)
            y[k],y[k+2*r]=self.butterfly(e[k],P,c,tag='U')
            y[k+r],y[k+3*r]=self.butterfly(e[k+r],Q,c,tag='V')
            self.mark('T',[y[k+i*r] for i in range(4)])
        return y

    def find(self):
        self.down=[-1]*len(self.cells)
        self.up=[-1]*len(self.cells)
        self.links=[]
        for u,t in enumerate(self.cells):
            a,b=self.pred(t.x),self.pred(t.y)
            if min(a,b)<0 or a==b or self.cells[a].turn or self.cells[b].turn:
                continue
            sa=self.wire(a,1-self.port(t.x))
            sb=self.wire(b,1-self.port(t.y))
            v,k,_=self.edges[sa]
            if v<=u or self.edges[sb][0]!=v:continue
            h=self.cells[v]
            if (h.turn!=t.turn and (t.turn,h.turn)!=(1,2)) or h.c!=t.c or k!=0:continue
            assert abs(h.y)==sb
            w=len(self.links)
            assert self.down[a]==self.down[b]==self.up[u]==self.up[v]==-1
            self.down[a]=self.down[b]=self.up[u]=self.up[v]=w
            self.links.append(D(a,b,u,v))

def kind(n,d):
    return ''.join(n.cells[i].tag for i in (d.a,d.b,d.u,d.v))

def guess(n,d):
    if n.cells[d.u].tag=='H' or n.cells[d.a].tag=='H':return 0
    if n.cells[d.b].tag=='E':
        j=n.up[d.b]
        if j>=0 and n.cells[n.links[j].a].tag=='H':
            return d.b&1
    return sparse(n,d)

class Generate(Emit):
    def __init__(self,n,rule=guess,out=None,proof=False):
        self.g=n
        if proof:
            out.write(("MIRROR" if any(z.tag=="M" for z in n.cells) else "SPLIT")+"".join(" "+str(k) for k in sorted(n.early))+"\n")
            out.write("ABDIAMOND 2\n")
            reference(n,out)
        if n.extra and out:
            from diamond_real import Signs
            out=Signs(n,out,proof)
            proof=True
        Fused.__init__(self,n.m,False,out=None,proof=proof)
        if out:
            self.dest=out
            out.write(f"ABFMA 3 {n.n} complex\n")
        self.scaled={}
        self.primary=s=bytearray(len(n.cells))
        self.live=ok=bytearray([1])*len(n.links)
        for d in n.links:
            v=rule(n,d)
            assert v in (0,1)
            a,b=phase(n,d)
            s[d.a]=v^a
            s[d.b]=v^b
        for j,d in enumerate(n.links):
            rot=n.cells[d.u].turn
            if rot:
                assert n.cells[d.v].turn in (1,2) and n.down[d.u]==n.down[d.v]==-1
                s[d.u],s[d.v]=rot-1,n.cells[d.v].turn-1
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

    def build(self):
        n=self.g
        for i,z in enumerate(n.cells):
            j=n.up[i]
            if i in n.eight:
                x,y,tails=n.eight[i]
                # The H8 implementation retains e (first input) and +/-h (second).
                # Use the *learned* virtual inputs to order these two tail pairs.
                def side(t):
                    w=n.cells[t].x
                    return self.primary[n.pred(w)]^n.port(w)
                if n.cells[n.links[n.down[tails[0]]].u].tag in ('M','L'):
                    assert side(tails[0])!=side(tails[1])
                    tails=sorted(tails,key=side)
                n.emit_tree(self,(x,y,tails))
            elif i in n.skip:continue
            elif j>=0 and self.live[j]:
                d=n.links[j]
                if i==d.v:continue
                assert i==d.u
                self.emit_pair(d)
            else:
                x,y=self.get(z.x),self.get(z.y)
                assert x and y
                if abs(z.y) in self.scaled:
                    assert not z.turn and j<0
                    # Record the *physical* coefficient also for the next diamond.
                    z.c=times(z.c,inverse(self.scaled[abs(z.y)]))
                assert abs(z.x) not in self.scaled
                for k in (0,1):
                    if k==self.primary[i] or not self.has(i):
                        self.put(i,k,direct(self.scalar,x,y,z.c,z.turn,k))
            if self.proof:
                self.dest.write("P "+" ".join(map(str,self.names))+"\n")
                self.names.clear()
        ans=[(self.get(a),self.get(b)) for a,b in n.outputs]
        assert all(a>0 and b>0 for a,b in ans)
        assert self.unity+self.fma==2*len(n.cells)-sum(self.live)-n.extra
        if self.dest:
            for a,b in ans:self.dest.write(f"Y {a} {b}\n")
        return ans

if __name__=='__main__':
    from collections import Counter
    for m in range(1,10):
        n=Bridge(m)
        p=Generate(n)
        p.build()
        print(m,p.unity+p.fma,count(m,True,False,True),Counter(kind(n,d) for d in n.links),Counter(kind(n,d) for d,t in zip(n.links,p.live) if not t))
