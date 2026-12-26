"""Independent two-stage proof. FMA relations in the first circuit satisfy
the DFT specification. Each marked value of the second circuit is then
proved equal to a value of the first circuit by local symbolic substitution.
The checker has no butterfly, diamond, orientation or count assumptions.
"""
from array import array
from pathlib import Path
from tempfile import TemporaryFile
import argparse

from verify_fused import Replay
from verify import product,equivalent,angle,invert,two


def add(src,sign=1,constant=()):
    return {(i,product(c,constant)):v*sign for (i,c),v in src.items()}


def join(dst,src):
    for k,m in src.items():
        w=dst.get(k,0)+m
        if w:dst[k]=w
        else:dst.pop(k,None)
    return dst


def unit(a):
    return {(a,()):1}


class Reference:
    def __init__(self,f):
        self.op=array("i")

        def view():
            for line in f:
                if line.split()[0]=="F":
                    self.op.extend(map(int,line.split()[1:]))
                yield line

        r=Replay(view())
        assert r.kind in ("complex","real") and not r.variable
        self.kind=r.kind
        seq=r.part(r.n,1,[0])
        assert r.wire==r.inputs+len(self.op)//3
        for x,y in seq:
            assert next(f).split()==["Y",str(x),str(y)]
        assert next(f).split()==["END"]
        self.size=r.inputs
        self.last=r.wire
        self.coeff=r.const
        self.out=seq
        self.n=r.n
        self.groups=r.groups

    def equal(self,expect,got,scale):
        assert self.size<expect<=self.last
        row=join({(expect,scale):1},add(got,-1))
        # Eliminate latest logical wires first. A bounded cut suffices for
        # these witnesses. Running out of space can only reject a proof.
        for _ in range(32):
            if not row:return True
            hi=max(i for i,c in row)
            if hi<=self.size:return equivalent(row,{})
            top={(i,c):w for (i,c),w in row.items() if i==hi}
            for k in top:del row[k]
            if equivalent(top,{}):continue
            j=3*(hi-self.size-1)
            x,y,t=self.op[j:j+3]
            for (i,c),v in top.items():
                join(row,{(abs(x),c):(v if x>0 else -v)})
                join(row,{(abs(y),product(c,self.coeff[t])):(v if y>0 else -v)})
        return False


def check(f):
    name,version=next(f).split()
    assert name=="ABDIAMOND" and version in ("1","2")
    scaled=version=="2"
    r=Reference(f)
    assert next(f).split()==["ABFMA","3" if scaled else "1",str(r.n),r.kind]
    where=array("i",range(r.size+1))
    gauge={}
    depth=array("I",[0])*(r.size+1)
    labels={}
    constants=[((),)]
    active=last=r.size
    free=nonunit=claims=0

    def get(x,terms=((),)):
        assert x and abs(x)<=last
        if abs(x)>active:
            a=labels[abs(x)]
        else:
            i=where[abs(x)]
            assert i>0
            a={(i,gauge.get(abs(x),())):1}
        row={}
        for c in terms:join(row,add(a,1 if x>0 else -1,c))
        return row

    for line in f:
        op,*args=line.split()
        z=list(map(int,args))
        if op=="Y":break
        if op=="C":
            assert len(z)%2==1
            v=two(z[0])
            assert abs(z[0])<=128
            for k,m in zip(z[1::2],z[2::2]):
                assert 2<=abs(m)<r.n.bit_length() and 0<k<2**(abs(m)-2)
                a=angle(1<<abs(m),k)
                v=product(v,a if m>0 else invert(a))
            assert v
            constants.append((v,))
        elif op=="D":
            i,j=z
            assert scaled and 0<=i<len(constants) and 0<=j<len(constants)
            assert len(constants[i])==len(constants[j])==1
            constants.append(constants[i]+constants[j])
        elif op=="F":
            x,y,c=z
            assert 0<=c<len(constants)
            row=join(get(x),get(y,constants[c]))
            last+=1
            free+=c==0
            nonunit+=c!=0
            labels[last]=row
            where.append(0)
            depth.append(1+max(depth[abs(x)],depth[abs(y)]))
        else:
            stride=3 if scaled else 2
            assert op=="P" and z and len(z)%stride==0
            for k in range(0,len(z),stride):
                i,j=z[k:k+2]
                t=z[k+2] if scaled else 0
                assert 0<=t<len(constants) and len(constants[t])==1
                c=constants[t][0]
                assert active<j<=last and not where[j]
                assert r.equal(i,labels[j],c),(i,j)
                where[j]=i
                if c:gauge[j]=c
                claims+=1
            labels.clear()
            active=last
    assert active==last and not labels
    for index,(i,j) in enumerate(r.out):
        if index:line=next(f)
        op,x,y=line.split()
        assert op=="Y" and 0<int(x)<=last and 0<=int(y)<=last
        assert where[int(x)]==i and where[int(y)]==j
        assert int(x) not in gauge and int(y) not in gauge
    assert next(f,None) is None
    return (r.n,r.groups,r.last-r.size,claims,len(constants)-1,free,nonunit,free+nonunit,max(depth))


def example(m,rot=False,real=False,tree=False):
    from diamond_emit import Network,Emit
    from diamond_real import Real
    assert not (real and rot)
    with TemporaryFile("w+",encoding="ascii") as f:
        Emit(Real(m,True,tree) if real else Network(m,True,rot,tree),out=f,proof=True).build()
        f.seek(0)
        return check(f)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="*")
    p.add_argument("--file",type=Path)
    p.add_argument("--rot",action="store_true")
    p.add_argument("--real",action="store_true")
    p.add_argument("--tree",action="store_true")
    a=p.parse_args()
    print("n,blocks,initial,proved,constants,add,fma,total,depth",flush=True)
    if a.file:
        assert not a.m
        with a.file.open(encoding="ascii") as f:
            print(*check(f),sep=",")
    else:
        for m in a.m or range(1,11):
            print(*example(m,a.rot,a.real,a.tree),sep=",",flush=True)
