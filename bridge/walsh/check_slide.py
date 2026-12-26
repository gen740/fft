"""Independent replay of any O group as the full signed complex DFT of its inputs."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from verify_fused import Replay,cs
import verify_diamond

class Direct(Replay):
    def part(self,n,step,offsets):
        if n!=8 or len(offsets)<4:
            return super().part(n,step,offsets)
        return self.block(step,offsets)

    def block(self,step,offsets):
        assert self.kind=='complex'
        src=[]
        for i in offsets:
            for j in range(8):
                b=2*((i+j*step)%self.n)
                src.append((b+1,b+2))
        target=[]
        for i in range(len(offsets)):
            for k in range(8):
                rows=[{},{}]
                for h,(x,y) in enumerate(src):
                    s=(-1)**((i&(h//8)).bit_count())
                    c,cc=cs(8,h*k)
                    t,tt=cs(8,h*k-2)
                    if c:
                        rows[0][x,cc]=rows[1][y,cc]=s*c
                    if t:
                        rows[1][x,tt]=s*t
                        rows[0][y,tt]=-s*t
                target.extend(rows)
        return self.read('O',src,target)

def check(f):
    assert __debug__
    prev=verify_diamond.Replay
    try:
        verify_diamond.Replay=Direct
        return verify_diamond.check(f)
    finally:
        verify_diamond.Replay=prev

if __name__=='__main__':
    assert __debug__
    print(*check(sys.stdin),sep=',')
