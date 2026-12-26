"""Read only ABFMA 3, verify every real coefficient in Q[z]/(z^(N/2)+1).
Compare with natural, positive, unnormalized Fourier columns without using FFT code.
"""
from functools import lru_cache
import sys

cache=lru_cache(32768)


class Ring:
    def __init__(self,n):
        self.n=n
        self.half=n//2
        self.zero=(0,())
        self.one=(0,((0,1),))

    def poly(self,terms,d=0):
        # Dyadic denominator 2^d. Powers differing by N/2 have opposite signs.
        coeff={}
        for i,x in terms:
            q,k=divmod(i,self.half)
            coeff[k]=coeff.get(k,0)+(-x if q&1 else x)
        coeff={k:v for k,v in coeff.items() if v}
        if not coeff:return self.zero
        j=min(d,min((v&-v).bit_length()-1 for v in coeff.values()))
        return (d-j,tuple((k,v>>j) for k,v in sorted(coeff.items())))

    @cache
    def neg(self,x):
        return x[0],tuple((k,-v) for k,v in x[1])

    @cache
    def add(self,x,y):
        d=max(x[0],y[0])
        return self.poly(((k,v<<(d-z[0])) for z in (x,y) for k,v in z[1]),d)

    @cache
    def mul(self,x,y):
        if x==self.one:return y
        if y==self.one:return x
        return self.poly(((i+j,a*b) for i,a in x[1] for j,b in y[1]),x[0]+y[0])

    @cache
    def cosine(self,k):
        return self.poly(((k,1),(-k,1)),1)

    @cache
    def secant(self,k):
        # 2 z^k/(1+z^(2k)) by a terminating geometric series.
        count=self.n//(4*(k&-k))
        out=self.poly(((k*(2*i+1),(-1)**i) for i in range(count)))
        assert self.mul(out,self.cosine(k))==self.one
        return out

    def constant(self,p,*args):
        c=self.one
        assert len(args)%2==0
        if p:
            assert self.n>=8 and abs(p)<=128
            a=self.cosine(self.n//8)
            factor=a if p<0 else self.add(a,a)
            for _ in range(abs(p)): c=self.mul(c,factor)
        for j,m in zip(args[::2],args[1::2]):
            assert 3<=abs(m)<=self.n.bit_length()-1 and 0<4*j<1<<abs(m)
            k=j*(self.n>>abs(m))
            c=self.mul(c,self.cosine(k) if m>0 else self.secant(k))
        return c


def check(lines):
    label,version,size,kind=next(lines).split()
    assert (label,version,kind)==("ABFMA","3","complex")
    n=int(size)
    assert n>=2 and not n&(n-1)
    r=Ring(n)
    constants=[r.one]
    ops=[]
    out=[]
    last={}
    for line in lines:
        op,*params=line.split()
        v=list(map(int,params))
        if op=="Y":
            assert len(v)==2 and min(v)>0
            out+=v
            continue
        assert not out
        if op=="C":constants.append(r.constant(*v))
        elif op=="D":
            i,j=v
            assert min(i,j)>=0
            constants.append(r.add(constants[i],constants[j]))
        else:
            assert op=="F"
            a,b,c=v
            top=2*n+len(ops)
            assert 1<=abs(a)<=top and 1<=abs(b)<=top and 0<=c<len(constants)
            ops.append((a,b,c))
            last[abs(a)]=last[abs(b)]=top+1
    assert len(out)==2*n
    for i in out:last[i]=float("inf")
    values={i:{i:r.one} for i in range(1,2*n+1)}
    for k,(a,b,c) in enumerate(ops,2*n+1):
        x,y=values[abs(a)],values[abs(b)]
        row=x.copy() if a>0 else {j:r.neg(q) for j,q in x.items()}
        factor=constants[c] if b>0 else r.neg(constants[c])
        for j,v in y.items():
            w=r.mul(factor,v)
            if j in row:w=r.add(row[j],w)
            if w!=r.zero:row[j]=w
            else:row.pop(j,None)
        values[k]=row
        for i in set((abs(a),abs(b))):
            if last[i]==k:del values[i]
    for k,i in enumerate(out):
        row=values[i]
        for j in range(2*n):
            phase=(j//2)*(k//2)%n
            if k%2==j%2:want=r.cosine(phase)
            elif n==2:want=r.zero
            else:want=r.cosine((phase+n//4*(1 if j%2 else -1))%n)
            assert row.get(j+1,r.zero)==want,(n,k,j)
    plain=sum(constants[c]==r.one for a,b,c in ops)
    return n,len(ops),len(ops)-plain,2*len(ops)-plain,len(constants)-1,4*n*n

if __name__=="__main__":
    if not __debug__:raise SystemExit("Use Python assertions")
    print(*check(sys.stdin),sep=",")
