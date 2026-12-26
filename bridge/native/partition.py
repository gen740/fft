"""Partition the certified scalar DAG into independent SIMD groups."""
import sys,json
from pathlib import Path
from collections import Counter,defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from run import ROOT, Generate, Mirror, route, orientation
from bench_native import program

class Graph(Mirror):
    def __init__(self, *a, **k):
        self.inside=False
        self.stages=[]
        self.blocks={}
        super().__init__(*a,**k)
    def branch(self,x,n):
        if self.inside:return super().branch(x,n)
        begin=len(self.cells)
        self.inside=n<=32
        ans=super().branch(x,n)
        self.inside=False
        i=len(self.stages)
        self.stages.append(n)
        if n<=32:
            for u in range(begin,len(self.cells)):self.blocks[u]=(i,0)
        else:
            r=n//4
            u=len(self.cells)-(8*r-2)
            for k in range(r):
                for _ in range(2):self.blocks[u]=(i,k%(r//2));u+=1
            for k in range(r):
                for _ in range(6 if k else 4):self.blocks[u]=(i,k%(r//2));u+=1
            assert u==len(self.cells)
        return ans

def partition(m=10):
    early,straight=route(m)
    n=Graph(m,True,mode=straight,early=early)
    p=Generate(n,orientation)
    p.build()
    out,ops=program(m)
    assert len(n.blocks)==len(n.cells) and len(ops)==p.unity+p.fma
    assert {p.get(t):i+j*(1<<m) for i,w in enumerate(n.outputs) for j,t in enumerate(w)}==out
    g={p.loc[n.wire(i,j)]:a for i,a in n.blocks.items() for j in range(2)}
    op=dict(enumerate(ops,1+n.base))
    for w in reversed(op):
        for v in map(abs,op[w][:2]):
            if v>n.base and v not in g:g[v]=g[w]
    groups=defaultdict(list)
    live=set(out)
    for w,(x,y,c) in op.items():
        groups[g[w]].append(w)
        for v in (abs(x),abs(y)):
            if v>n.base and g[w]!=g[v]:
                assert g[v][0]<g[w][0],(g[v],g[w])
                live.add(v)
    return n.stages,op,out,groups,live

def key(op,group,live):
    ids={w:i for i,w in enumerate(group)}
    ext={}
    def local(v):
        v=abs(v)
        if v in ids:return ids[v]
        return ext.setdefault(v,-1-len(ext))
    sig=tuple((local(op[w][0]),local(op[w][1]),w in live) for w in group)
    return sig,list(ext)
if __name__=='__main__':
    stages,op,out,groups,live=partition()
    sigs={}
    summary=Counter()
    for (s,j),ws in groups.items():
        h,e=key(op,ws,live)
        summary[stages[s],sigs.setdefault(h,len(sigs)),len(ws),len(e),len(live.intersection(ws))]+=1
    print(summary)
