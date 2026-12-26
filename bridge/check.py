"""Strict verification. Imports only independent proof readers from the parent."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import verify_diamond as verifier
from verify_fused import Replay, cs

class Split(Replay):
    """Check against an unscaled positive DFT. Direct expansion of j=4l±1."""
    def part(self,n,step,offsets):
        assert self.kind=='complex' and not self.variable
        if len(offsets)>1 or n.bit_length()-1 in self.early:
            return super().part(n,step,offsets)
        if n==1:return [(2*(offsets[0]%self.n)+1,2*(offsets[0]%self.n)+2)]
        if n<=2:
            return super().part(n,step,offsets)
        i,=offsets
        r=n//4
        even=self.part(2*r,step*2,[i])
        plus=self.part(r,step*4,[i+step])
        minus=self.part(r,step*4,[i-step])
        want=[{(p,()):1,(q,()):sgn} for sgn in (1,-1)
              for a,b in zip(plus,minus) for p,q in zip(a,b)]
        h=self.read("H",plus+minus,want)
        out=[None]*n
        for k in range(r):
            b,c=h[k],h[k+r]
            want=[]
            for j in range(k,n,r):
                co,a=cs(n,j)
                si,d=cs(n,j-r)
                for l in (0,1):
                    row={(even[j%(2*r)][l],()):1}
                    if co:row[b[l],a]=co
                    if si:row[c[1-l],d]=si if l else -si
                    want.append(row)
            out[k::r]=self.read('T',[even[k],even[k+r],b,c],want)
        return out

def check(f):
    if not __debug__:raise RuntimeError("assertions required")
    head,*bits=next(f).split()
    assert head in ("SPLIT","MIRROR")
    class Reader(Split):
        early=frozenset(map(int,bits))
        def part(self,n,step,offsets):
            if head=='MIRROR' and n==8 and len(offsets)==2:
                from walsh.check_slide import Direct
                return Direct.block(self,step,offsets)
            return super().part(n,step,offsets)
    assert all(k>=3 for k in Reader.early)
    original=verifier.Replay
    try:
        verifier.Replay=Reader
        return verifier.check(f)
    finally:
        verifier.Replay=original

if __name__=='__main__':
    import gzip
    for path in sys.argv[1:]:
        with (gzip.open if path.endswith('.gz') else open)(path,'rt') as proof:
            print(*check(proof),sep=',')
