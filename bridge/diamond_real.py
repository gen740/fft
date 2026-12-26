"""Paired scalar graph for real data. Imaginary endpoints are structural zeros."""
from diamond import Network,ONE,cosine,times,inverse
import argparse


class Signs:
    """Move output conjugations into the signs of actual instructions."""
    def __init__(self,n,out,proof):
        self.n,self.out,self.proof=n,out,proof
        self.last=n.base
        self.pending=[]
        self.negative=set()

    def switch(self,x):
        return -x if abs(x) in self.negative else x

    def write(self,s):
        if s[0]=="F":
            self.pending.append(tuple(map(int,s.split()[1:])))
        elif s[0]=="P":
            v=list(map(int,s.split()[1:]))
            h=3 if self.n.rot else 2
            for i,j in zip(v[::h],v[1::h]):
                if i in self.n.neg:self.negative.add(j)
            for a,b,c in self.pending:
                self.last+=1
                k=-1 if self.last in self.negative else 1
                self.out.write(f"F {k*self.switch(a)} {k*self.switch(b)} {c}\n")
            self.pending.clear()
            if self.proof:self.out.write(s)
        elif s[0]=="Y":
            assert not self.pending
            a,b=map(int,s.split()[1:])
            assert self.switch(a)>0 and self.switch(b)>=0
            self.out.write(f"Y {self.switch(a)} {self.switch(b)}\n")
        else:self.out.write(s)


class Real(Network):
    def __init__(self,m,proof=False,tree=False):
        self.m=m
        self.n=1<<m
        self.base=self.n
        self.real=True
        self.rot=False
        self.cells=[]
        self.special=[]
        self.neg=set()
        self.marks={} if proof else None
        self.ports=[(i+1,0) for i in range(self.n)]
        self.outputs=self.branch(self.ports,self.n)
        self.connect()
        self.trees(tree)

    def note(self,kind,vals):
        self.neg.update(-v for a in vals for v in a if v<0)
        self.mark(kind,[(abs(x),abs(y)) for x,y in vals])

    def branch(self,x,n):
        if n<=2:
            start=len(self.cells)
            y=[a for a,b in x]
            assert all(not b for a,b in x)
            d=len(y).bit_length()-1
            for j in range(d):
                h=1<<j
                for i in range(len(y)):
                    if not i&h:y[i],y[i+h]=self.append(y[i],y[i+h])
            if d==3:
                self.special.append((list(range(start,len(self.cells))),[a for a,b in x],y))
            out=[(v,0) for v in y]
            self.note("W",out)
            return out
        m=n.bit_length()-1
        r=n//4
        g=len(x)//n
        even=self.branch(x[::2],2*r)
        odd=[]
        for i in range(0,len(x),n):
            odd.extend(x[i+1:i+n:4])
            odd.append(x[i+n-1])
            odd.extend(x[i+3:i+n-1:4])
        bc=self.branch(odd,r)
        y=[None]*((2*r+1)*g)
        for k in range(r//2+1):
            c=cosine(m,k)
            for j in range(g):
                e=j*(r+1)
                o=j*(r//2+1)*2
                u=even[e+k]
                w=even[e+r-k]
                b,z=bc[o+k],bc[o+(r//2+1)+k]
                if not k:
                    a,d=self.append(u[0],b[0],tag="U")
                    pos=(0,r,2*r)
                    block=[(a,0),(w[0],z[0]),(d,0)]
                elif 2*k==r:
                    a,d=self.append(u[0],b[0],c,tag="T")
                    t,v=self.append(u[1],z[0],c,tag="T")
                    pos=(k,r+k)
                    block=[(a,t),(d,-v)]
                else:
                    t=times(cosine(m,r-k),inverse(c))
                    p,q=self.butterfly(b,(-z[1],z[0]),t,1,"R")
                    a,d=self.butterfly(u,p,c,tag="U")
                    h,v=self.butterfly((w[0],-w[1]),q,c,tag="V")
                    pos=(k,r+k,2*r-k,r-k)
                    block=[a,h,(d[0],-d[1]),(v[0],-v[1])]
                for i,v in zip(pos,block):y[j*(2*r+1)+i]=v
                self.note("T",block)
        assert None not in y
        return y

    def emit_tree(self,p,block):
        # Only rows 0 and 4 of the two pairs (0,7),(4,3) need to survive.
        # Relabel Walsh characters so that the demanded primaries are
        # those rows. The corresponding retained operands are e and +/-h.
        x,out,tails=block
        a,b=tails
        u,v=(out.index(self.wire(i,p.primary[i])) for i in tails)
        assert out[u^4]==self.wire(a,1-p.primary[a])
        assert out[v^4]==self.wire(b,1-p.primary[b])
        w=u^v
        k=next(j for j in (1,2,4) if j not in (0,w,4,w^4))
        T={(4 if j&1 else 0)^(w if j&2 else 0)^(k if j&4 else 0):
           (7 if j&1 else 0)^(4 if j&2 else 0)^(1 if j&4 else 0)
           for j in range(8)}
        assert len(T)==len(set(T.values()))==8
        def dot(i,j):return (i&j).bit_count()&1
        z=[(-1)**dot(T[u],i)*p.get(x[sum(j*dot(i,T[j]) for j in (1,2,4))])
           for i in range(8)]
        from fused import TWO
        f=lambda i,j,c=ONE:p.scalar(i,j,c)
        l,m=f(z[4],-z[2]),f(z[3],z[5])
        c,d=f(z[0],z[6]),f(z[7],-z[1])
        e,g=f(m,c),f(l,d)
        hub=f(e,g)
        r,s=f(hub,z[1],TWO),f(hub,-z[0],TWO)
        t,y=f(r,-z[4],TWO),f(s,-z[5],TWO)
        first=f(r,z[2],TWO)
        fourth=f(-s,z[3],TWO)
        ans=[first,f(-t,c,TWO),f(-y,l,TWO),None,fourth,
             f(-y,d,TWO),f(t,-m,TWO),None]
        for i,w in enumerate(out):
            actual=ans[T[i^u]]
            if actual is not None:
                p.put(self.pred(w),self.port(w),actual)
        for w,actual,sign in ((self.cells[a].x,e,1),
                              (self.cells[b].y,g,1 if p.primary[b] else -1)):
            assert w>0
            p.put(self.pred(w),self.port(w),actual)
            if sign<0:
                p.loc[w]=-actual
                if p.proof:p.dest.negative.add(actual)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="+")
    for m in p.parse_args().m:
        Real(m).profile()
