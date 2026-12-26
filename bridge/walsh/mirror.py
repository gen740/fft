from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bridge import *
from collections import Counter

class Mirror(Bridge):
    def branch(self,x,n):
        if n==8 and len(x)==16:
            return mirror(self,x)
        return super().branch(x,n)

    def trees(self,tree):
        super().trees(tree)
        for idx,(x,y,tails) in self.eight.items():
            if idx&1 and self.cells[self.links[self.down[tails[0]]].u].tag in ('M','L'):
                tails.reverse()

def choose(n,d):
    if n.cells[d.a].tag=='A':return 1^guess(n,d)
    k=n.down[d.v]
    if k>=0 and n.cells[n.links[k].u].tag=="M" and n.links[k].a==d.v:
        return 1^guess(n,d)
    return guess(n,d)

def mirror(n,x):
    old,n.marks=n.marks,None
    a=n.leaf(x[::4])
    b=n.leaf(x[2::4])
    t=n.leaf([x[j+k] for j in (0,8) for k in (1,5,7,3)])
    def i(q):return -q[1],q[0]
    out=[]
    for j in (0,2):
        q=[None]*8
        x0,x1=n.butterfly(a[j],b[j],tag='U')
        q[0],q[4]=n.butterfly(x0,t[2*j],tag='U')
        q[2],q[6]=n.butterfly(x1,i(t[2*j+2]),tag='V')
        m,p=n.butterfly(a[j+1],t[2*j+1],cosine(3,1),tag='M')
        l,r=n.butterfly(b[j+1],t[2*j+3],cosine(3,1),tag='L')
        q[1],q[7]=n.butterfly(m,i(l),tag='A')
        q[5],q[3]=n.butterfly(p,i(r),tag='B')
        out+=q
    n.marks=old
    n.mark('O',out)
    return out

if __name__=='__main__':
    from check import Split
    from check_slide import Direct
    import verify_diamond
    from io import StringIO
    class R(Split):
        early={4,5}
        def part(self,n,step,off):
            if n==8 and len(off)==2:
                return Direct.block(self,step,off)
            return super().part(n,step,off)
    verify_diamond.Replay=R
    for m in range(5,10):
        n=Mirror(m,True,early=(4,5))
        f=StringIO()
        p=Generate(n,choose,f,True)
        p.build()
        f.seek(0)
        assert next(f).split()==["MIRROR","4","5"]
        print(*verify_diamond.check(f),len(p.live)-sum(p.live),sep=',')
