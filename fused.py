"""Exact real FMA circuits for positive complex and real-input DFTs.

F i j c appends sign(i)*wire[abs(i)] + sign(j)*constant[c]*wire[abs(j)].
Constant 0 denotes one, C declarations use the same basis as program.py.
Both references are nonzero. The zero sentinel is only for structural zeros
in the real input version, never an operand of F. No output scaling.
"""
import argparse
import csv
import sys

from program import ONE, cosine, times, inverse, numerical


TWO = (2, ())


def prior(m, real):
    # Linzer & Feig (1993), complex or real input
    n = 1 << m
    c = ((24*m-16)*n+18-2*(-1)**m)//9
    return c//2-n+2 if real else c


def count(m, real):
    n = 1 << m
    c = (5*m-3)*(n//2)+2-2*max(m-4,0)**2
    return c//2-n+2 if real else c


def table(last):
    f = csv.writer(sys.stdout,lineterminator="\n")
    f.writerow(("n","lf","fused","lf_real","fused_real"))
    for m in range(1,last+1):
        f.writerow((1<<m,prior(m,False),count(m,False),prior(m,True),count(m,True)))


class Fused:
    def __init__(self,m,real=False,out=None,proof=False,values=None):
        assert m >= 1
        self.n = 1 << m
        self.m,self.real = m,real
        self.dest,self.proof = out,proof
        self.size = self.n if real else 2*self.n
        self.data = [None]+list(values) if values is not None else None
        if self.data is not None:
            assert len(self.data)==self.size+1
        self.coeff = {ONE:0}
        self.unity = self.fma = 0
        if out:
            out.write(f"ABFMA 1 {self.n} {'real' if real else 'complex'}\n")

    def mark(self,label,pairs):
        if self.proof:
            self.dest.write(label+"".join(f" {x} {y}" for x,y in pairs)+"\n")

    def scalar(self,x,y,c):
        if not y:
            return x
        if not x:
            assert c==ONE
            return y
        if c not in self.coeff:
            self.coeff[c]=len(self.coeff)
            if self.dest:
                self.dest.write("C "+str(c[0])+"".join(f" {k} {m}" for k,m in c[1])+"\n")
        if self.dest:
            self.dest.write(f"F {x} {y} {self.coeff[c]}\n")
        self.unity += c==ONE
        self.fma += c!=ONE
        self.size += 1
        if self.data:
            a,b=self.data[abs(x)],self.data[abs(y)]
            a,b=(a if x>0 else -a),(b if y>0 else -b)
            from math import fma
            self.data.append(fma(numerical(c),b,a))
        return self.size

    def op(self,x,y,c=ONE,sy=1,sx=1):
        return (self.scalar(sx*x[0],sy*y[0],c),self.scalar(sx*x[1],sy*y[1],c))

    def leaf(self,z):
        f = self.op
        n = len(z)
        if n==1:
            return z
        if n==2:
            return [f(z[0],z[1]),f(z[0],z[1],sy=-1)]
        if n==8:
            # The same tree found by tree8.cpp. Move the half into the
            # correction terms, so all eight outputs are unscaled.
            a,b = f(z[4],z[2],sy=-1),f(z[3],z[5])
            c,d = f(z[0],z[6]),f(z[7],z[1],sy=-1)
            e,h = f(b,c),f(a,d)
            hub = f(e,h)
            p,q = f(hub,z[1],TWO),f(hub,z[0],TWO,-1)
            r,s = f(p,z[4],TWO,-1),f(q,z[5],TWO,-1)
            y0,y4 = f(p,z[2],TWO),f(q,z[3],TWO,sx=-1)
            return [y0,f(r,c,TWO,sx=-1),f(s,a,TWO,sx=-1),f(y4,h,TWO),
                    y4,f(s,d,TWO,sx=-1),f(r,b,TWO,-1),f(y0,e,TWO,sx=-1)]

        # Sussman's half-output recursion, count (G). A partial block of
        # length t returns the low half (+) or the high half (-) of its rows.
        made = {}
        def partial(base,t,side):
            if t==1:
                return [z[base]]
            if t==2:
                return [f(z[base],z[base+1],sy=side)]
            u=t//4
            left,right = pair(base,2*u,1),pair(base+2*u,2*u,-1)
            y = [None]*(2*u if side else t)
            for i in range(u):
                high = 2*i>=u
                sig = side or (1 if high else -1)
                pivot = sig if high else -sig
                w = f(left[i],right[i],sy=pivot)
                a = base+int(high)*u
                l = pair(a,u,-1 if high else 1)[i%max(u//2,1)]
                r = pair(a+2*u,u,-1 if high else 1)[i%max(u//2,1)]
                p = f(w,r,TWO,sig)
                q = f(w,l,TWO,-1 if high else 1,1 if high else -1)
                j = i if side or sig>0 else i+2*u
                y[j],y[j+u] = p,q
                if not side:
                    j = j^int(2*u)
                    y[j],y[j+u] = f(p,left[i],TWO,sx=-1),f(q,right[i],TWO,-sig)
            return y

        def pair(start,t,s):
            key = (start,t,s)
            if key not in made:
                made[key] = partial(*key)
            return made[key]
        return partial(0,n,0)

    def branch(self,x,n):
        if n<=2:
            y = self.leaf(x)
            self.mark("W",y)
            return y
        r=n//4
        g=len(x)//n
        A = self.branch(x[::2],2*r)
        odd = []
        for i in range(0,len(x),n):
            odd.extend(x[i+1:i+n:4])
            odd.append(x[i+n-1])
            odd.extend(x[i+3:i+n-1:4])
        BC = self.branch(odd,r)
        t = 2*r+1 if self.real else n
        ea,ob = (r+1,r//2+1) if self.real else (2*r,r)
        y = [None]*(t*g)
        f=self.op
        m=n.bit_length()-1
        for k in range(r//2+1 if self.real else r):
            c = cosine(m,min(k,r-k))
            if k:
                v = times(cosine(m,max(k,r-k)),inverse(c))
            for i in range(g):
                u = A[i*ea+k]
                w = A[i*ea+(r-k if self.real else k+r)]
                b,z = BC[2*i*ob+k],BC[(2*i+1)*ob+k]
                iz = -z[1],z[0]
                if self.real and not k:
                    pos,res = (0,r,2*r),[f(u,b),(w[0],z[0]),f(u,b,sy=-1)]
                elif self.real and 2*k==r:
                    pos,res = (k,k+r),[f(u,(b[0],z[0]),c),f((u[0],-u[1]),(-b[0],z[0]),c)]
                else:
                    if not k:
                        p,q=b,iz
                    elif 2*k<=r:
                        p,q=f(b,iz,v),f(iz,b,v,-1)
                    else:
                        p,q=f(iz,b,v),f(b,iz,v,1,-1)
                    if self.real:
                        q=q[0],-q[1]
                        pos=(k,r+k,2*r-k,r-k)
                        res=[f(u,p,c),f((w[0],-w[1]),(q[0],-q[1]),c),
                             f((u[0],-u[1]),(-p[0],p[1]),c),
                             f(w,q,c,-1)]
                    else:
                        pos=(k,k+r,k+2*r,k+3*r)
                        res=[f(u,p,c),f(w,q,c),f(u,p,c,-1),f(w,q,c,-1)]
                self.mark("T",res)
                for j,pair in zip(pos,res):
                    y[i*t+j]=pair
        assert None not in y
        return y

    def build(self):
        x = [(j+1,0) if self.real else (2*j+1,2*j+2) for j in range(self.n)]
        y = self.branch(x,self.n)
        assert all(i>0 and j>=0 for i,j in y)
        assert self.unity+self.fma==count(self.m,self.real)
        if self.dest:
            for a,b in y:
                self.dest.write(f"Y {a} {b}\n")
        if self.data:
            return [complex(self.data[a],self.data[b] if b else 0) for a,b in y]
        return y


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("m",type=int,nargs="?",default=10)
    p.add_argument("--real",action="store_true")
    p.add_argument("--proof",action="store_true")
    p.add_argument("--slp",action="store_true")
    a = p.parse_args()
    if a.proof or a.slp:
        Fused(a.m,a.real,sys.stdout,a.proof).build()
    else:
        table(a.m)
