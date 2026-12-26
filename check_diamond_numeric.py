"""Replay the exact exported coefficient and instruction stream on real data."""
import cmath
import csv
import io
import math
from pathlib import Path
from random import Random
import sys

from diamond_emit import Emit,Network
from diamond_real import Real
from program import numerical

HERE=Path(__file__).resolve().parent


def load(m,real):
    graph=Real(m,False,True) if real else Network(m,False,True,True)
    f=io.StringIO()
    Emit(graph,out=f).build()
    lines=f.getvalue().splitlines()
    assert lines[0].split()[2:]==[str(1<<m),"real" if real else "complex"]
    constants=[1.]
    ops=[]
    bins=[]
    for line in lines[1:]:
        tag,*args=line.split()
        v=list(map(int,args))
        if tag=="C":constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
        elif tag=="D":constants.append(constants[v[0]]+constants[v[1]])
        elif tag=="F":ops.append((v[0],v[1],constants[v[2]]))
        elif tag=="Y":bins.append(v)
        else:raise ValueError(tag)
    return constants,ops,bins


def run(m,real,proof):
    constants,ops,bins=load(m,real)
    n=1<<m
    assert len(ops)==int(proof[n]["total"])
    assert len(bins)==(n//2+1 if real else n)
    roots=[cmath.exp(2j*math.pi*x/n) for x in range(n)]
    rng=Random(139537+2*m+int(real))
    largest=0
    for kind in range(4):
        if kind==0:
            x=[0.]*n
            x[n-1]=1.
        elif kind==1:x=[(-1.)**j for j in range(n)]
        else:
            x=[rng.uniform(-1,1) for _ in range(n)]
            if not real:x=[complex(a,rng.uniform(-1,1)) for a in x]
        data=[0.]+(x if real else [a for z in x for a in (z.real,z.imag)])
        def read(i):return data[i] if i>=0 else -data[-i]
        for u,v,c in ops:data.append(math.fma(c,read(v),read(u)))
        got=[complex(read(a),read(b)) for a,b in bins]
        ref=[]
        for k in range(len(got)):
            factors=[z*roots[(i*k)&(n-1)] for i,z in enumerate(x)]
            ref.append(complex(math.fsum(z.real for z in factors),math.fsum(z.imag for z in factors)))
        rel=math.sqrt(math.fsum(abs(a-b)**2 for a,b in zip(got,ref))/math.fsum(abs(z)**2 for z in ref))
        assert rel<1.e-13
        largest=max(rel,largest)
    return n,len(bins),len(ops),len(constants)-1,largest


if __name__=="__main__":
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(("kind","n","bins","ops","declared","max_relative_l2"))
    for real in (False,True):
        kind="real" if real else "complex"
        with (HERE/f"diamond_{kind}8.csv").open() as f:proof={int(r["n"]):r for r in csv.DictReader(f)}
        for m in range(1,11):out.writerow((kind,*run(m,real,proof)))
