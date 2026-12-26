"""Independent local checker for fused.py --proof. No floating-point arithmetic."""
from pathlib import Path
from tempfile import TemporaryFile
import argparse
from verify import angle, equivalent, invert, product, two


def cs(n,k):
    k %= n
    if k*2 > n:
        k = n-k
    if k*4==n:
        return 0,()
    return (1,angle(n,k)) if 4*k<n else (-1,angle(n,n//2-k))


class Replay:
    def __init__(self,f):
        self.f=f
        name,version,n,kind=next(f).split()
        assert name=="ABFMA" and version in ("1","2")
        assert kind in ("real","complex","square","hart") or kind.startswith("rect")
        self.kind=kind
        self.variable=version=="2"
        self.real=kind in ("real","hart")
        self.n=int(n)
        assert self.n>=2 and self.n&(self.n-1)==0
        self.height=int(kind[4:]) if kind.startswith("rect") else self.n if kind=="square" else None
        if self.height is not None:
            assert self.height>=2 and self.height&(self.height-1)==0
        self.const=[()]
        self.wire=self.inputs=self.n*(2-self.real)*(self.height or 1)
        self.label={}
        self.src=None
        self.groups=self.add=self.fma=0

    def read(self,tag,src,want):
        ids=[i for pair in src for i in pair if i]
        rows={i:{(i,two(-self.label.get(i,0))):1} for i in ids}
        assert len(rows)==len(ids)
        scale=None
        while True:
            op,*rest=next(self.f).split()
            args=list(map(int,rest))
            if op=="S":
                assert self.variable and scale is None and len(args)==len(want)
                scale=args
                continue
            if op==tag:
                assert len(want)==len(args)
                assert (scale is not None)==self.variable
                for z,(j,w) in enumerate(zip(args,want)):
                    d=scale[z] if scale is not None else 0
                    if not w:
                        assert self.real and not j and not d
                    else:
                        assert j>0 and -128<=d<=128
                        if d:
                            assert j>self.inputs
                            w={(k,product(v,two(-d))):m for (k,v),m in w.items()}
                        if self.variable:
                            assert self.label.setdefault(j,d)==d
                        assert equivalent(rows[j],w),(tag,self.wire,j,rows.get(j),w)
                self.groups+=1
                return list(zip(args[::2],args[1::2]))
            assert scale is None
            if op=="C":
                assert len(args)%2==1
                v=two(args[0])
                for j,m in zip(args[1::2],args[2::2]):
                    assert 2<=abs(m)<self.n.bit_length() and 0<j<2**(abs(m)-2)
                    u=angle(1<<abs(m),j)
                    v=product(v,u if m>0 else invert(u))
                self.const.append(v)
                continue
            assert op=="F" and len(args)==3
            a,b,c=args
            assert a and b and 0<=c<len(self.const)
            z={k:(v if a>0 else -v) for k,v in rows[abs(a)].items()}
            for (i,w),v in rows[abs(b)].items():
                key=i,product(w,self.const[c])
                z[key]=z.get(key,0)+(v if b>0 else -v)
                if not z[key]:
                    del z[key]
            self.wire+=1
            self.add+=c==0
            self.fma+=c!=0
            rows[self.wire]=z

    def part(self,n,step,offsets):
        if n<=2:
            src=[]
            for i in offsets:
                for j in range(n):
                    k=(i+j*step)%self.n
                    if self.src is not None:
                        src.append(self.src[k])
                    else:
                        src.append((k+1,0) if self.real else (2*k+1,2*k+2))
            target=[{(q[a],()):(-1)**((i&j).bit_count()) for i,q in enumerate(src) if q[a]}
                    for j in range(len(src)) for a in (0,1)]
            return self.read("W",src,target)
        r=n//4
        a=self.part(2*r,2*step,offsets)
        b=self.part(r,4*step,[i+step*s for i in offsets for s in (1,-1)])
        def size(w):
            return w//2+1 if self.real else w
        def freq(k,w):
            k%=w
            if self.real and 2*k>w:
                return w-k,-1
            return k,1
        out=[None]*(size(n)*len(offsets))
        for h in range(size(r)):
            peaks=list(dict.fromkeys(freq(k,n)[0] for k in range(h,n,r)))
            for i in range(len(offsets)):
                src=set()
                want=[]
                for k in peaks:
                    j,s=freq(k,2*r)
                    l,t=freq(k,r)
                    u,v,w=a[i*size(2*r)+j],b[2*i*size(r)+l],b[(2*i+1)*size(r)+l]
                    src.update([u,v,w])
                    c,cc=cs(n,k)
                    d,dd=cs(n,k-r)
                    for lane in (0,1):
                        row={}
                        for wire,sig,coef in [(u[lane],s if lane else 1,()),
                                             (v[lane],c*(t if lane else 1),cc),
                                             (w[1-lane],d*(1 if lane else -t),dd)]:
                            if wire and sig:
                                assert (wire,coef) not in row
                                row[wire,coef]=sig
                        want.append(row)
                for k,w in zip(peaks,self.read("T",src,want)):
                    pos=i*size(n)+k
                    assert out[pos] is None
                    out[pos]=w
        assert None not in out
        return out

    def check(self):
        if self.height:
            n=self.n
            seq=[(2*i+1,2*i+2) for i in range(n*self.height)]
            for j in range(self.height):
                self.src=seq[j*n:(j+1)*n]
                seq[j*n:(j+1)*n]=self.part(n,1,[0])
            self.n=self.height
            for j in range(n):
                self.src=seq[j::n]
                seq[j::n]=self.part(self.height,1,[0])
            self.n=n
        else:
            seq=self.part(self.n,1,[0])
            if self.kind=="hart":
                v=seq+[None]*(self.n//2-1)
                for k in range(1,self.n//2):
                    a,b=seq[k]
                    yes={(a,()):1,(b,()):1}
                    no={(a,()):1,(b,()):-1}
                    v[k],v[-k]=self.read("H",[seq[k]],[yes,{},no,{}])
                seq=v
        for a,b in seq:
            assert self.label.get(a,0)==self.label.get(b,0)==0
            assert next(self.f).split()==["Y",str(a),str(b)]
        assert next(self.f,None) is None
        m=self.n.bit_length()-1
        # Recount by the depth distribution of all terminal Walsh blocks.
        def tally(t,g):
            if t<=2:
                d=g+int(t==2)
                return (3*d+1)*(1<<d)//4-int(d==3)
            return tally(t//2,g)+tally(t//4,g+1)+((3*t//2-2)<<g)
        half=tally(self.n,0)
        assert half==(5*m-3)*self.n//4+1-max(0,m-4)**2
        need=half-self.n+2 if self.real else 2*half
        if self.kind=="hart":
            need+=self.n-2
        if self.height:
            need=need*self.height+2*self.n*tally(self.height,0)
        assert self.add+self.fma==need
        return self.n,self.kind,self.groups,len(self.const)-1,self.add,self.fma,self.add+self.fma


def replay(m,real):
    from fused import Fused
    with TemporaryFile("w+",encoding="ascii") as f:
        Fused(m,real,f,True).build()
        f.seek(0)
        return Replay(f).check()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="*")
    p.add_argument("--file",type=Path)
    args=p.parse_args()
    print("n,kind,blocks,constants,add,fma,flaps",flush=True)
    if args.file:
        assert not args.m
        with args.file.open(encoding="ascii") as f:
            print(*Replay(f).check(),sep=",")
    else:
        for m in args.m or range(1,11):
            for real in (False,True):
                print(*replay(m,real),sep=",",flush=True)
