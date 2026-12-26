"""Move one Walsh axis across the inner F4 and the E stage of F8."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from diamond import Network, cosine
from diamond_emit import Emit, count, sparse
from io import StringIO

class Slide(Network):
    def __init__(self,m,proof=False):
        self.blocks=[]
        super().__init__(m,proof,True,True)
    def branch(self,x,n):
        if n!=8 or len(x)<32:return super().branch(x,n)
        self.blocks.append((len(self.cells),len(x)//n))
        old,self.marks=self.marks,None
        def split(seq,fft):
            r=len(seq)//2
            y=fft(seq[:r])+fft(seq[r:])
            for j in range(r):
                y[j],y[j+r]=self.butterfly(y[j],y[j+r],tag="S")
            return y
        def odd(y):
            v=self.leaf(y)
            for j in range(0,len(y),4):
                a,b=v[j+1],v[j+3]
                v[j+1],v[j+3]=self.butterfly(a,(-b[1],b[0]),tag="E")
            return v
        a=split(x[::2],lambda y:self.branch(y,4))
        b=split([x[j+k] for j in range(0,len(x),8) for k in (1,5,7,3)],odd)
        out=[]
        for j in range(0,len(a),4):
            q=[None]*8
            for k in range(4):
                z=b[j+k]
                c=cosine(3,k&1)
                if k==2:z=(-z[1],z[0])
                if k==3:z=(-z[0],-z[1])
                q[k],q[k+4]=self.butterfly(a[j+k],z,c,tag="UV"[k//2])
            out+=q
        self.marks=old
        self.mark('O',out)
        return out

def orient(n):
    q=[sparse(n,d) for d in n.links]
    for j,d in enumerate(n.links):
        a=n.cells[d.a]
        if n.cells[d.u].tag=='S' and a.tag=='W' and d.u&1 and n.pred(n.cells[n.pred(n.cells[n.pred(a.x)].x)].x)<0:
            q[j]^=1
        if a.tag=='S' and n.cells[d.u].tag=='U' and not d.u&1 and n.cells[n.pred(a.x)].tag=='U':
            q[j]^=1
    for j,d in enumerate(n.links):
        if n.cells[d.a].tag!='S' or n.cells[d.u].tag!='V':continue
        k=n.down[d.u]
        if k<0 or n.links[k].a!=d.u:continue
        u=n.cells[d.b]
        if (n.port(u.x)^q[n.up[d.b]])==0:q[k]^=1
    return q


if __name__=='__main__':
    from check_slide import check
    print("n,baseline,stale_orientation,proposed,expected_saving,add,fma,flop,depth,misses")
    for m in range(3,10):
        n=Slide(m,True)
        baseline=count(m,True,False,True)
        stale=Emit(n)
        stale.build()
        f=StringIO()
        p=Emit(n,orient(n),f,True)
        p.build()
        f.seek(0)
        k,_,_,_,_,a,b,c,d=check(f)
        saving=sum(2*g for _,g in n.blocks)
        assert k==n.n and c==baseline-saving and a==p.unity and b==p.fma
        print(n.n,baseline,stale.fma+stale.unity,c,saving,a,b,c+b,d,len(n.links)-sum(p.live),sep=',')
