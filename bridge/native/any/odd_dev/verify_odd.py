"""Verify the mathematical odd-codelet and CRT identities with integers."""
import csv
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run with assertions")
source = ''.join((Path(__file__).with_name('odd.cpp')).read_text().split())
# Keep the mathematical reconstruction tied to the two stage maps.
for expression in (
    'index[s*len+j]=(s*len*inverse(len,b)+b*j)%n;',
    'index[r*len+q]=((r*len*inverse(len,a)+q*a)%n);',
    'cosine[i]=__cospi(2.*i/len);sine[i]=__sinpi(2.*i/len);',
    'autoa=read(1+j),b=read(D-1-j);',
    'e[j]=a+b;autoz=a-b;o[j]=vextq_f64(z,z,1)*V{-1.,1.};dc+=e[j];',
    'Vc=x,s=o[0]*t.sine[k];c=vfmaq_n_f64(c,e[0],t.cosine[k]);',
    'intq=(k*(1+j))%D;c=vfmaq_n_f64(c,e[j],t.cosine[q]);s=vfmaq_n_f64(s,o[j],t.sine[q]);',
    'write(k,c+s);write(D-k,c-s);',
    'vst1q_f64(y+2*(j+w*u),z);', 'vld1q_f64(x+2*(D*j+u))',
):
    assert expression in source, expression


def verify_radix(d):
    h = d // 2
    # For each input/output pair compare integer exponents in Z/d.
    # c + i*s is the positive root, c - i*s its inverse.
    phases = [[None]*d for _ in range(d)]
    phases[0] = [0]*d
    for k in range(1,h+1):
        phases[k][0] = phases[d-k][0] = 0
        for j in range(1,h+1):
            q = (k*j) % d
            phases[k][j] = phases[d-k][d-j] = q
            phases[k][d-j] = phases[d-k][j] = (-q) % d
    assert phases == [[k*j % d for j in range(d)] for k in range(d)]


def index(d,w):
    inv = next(i for i in range(1,w) if d*i % w == 1)
    n = d*w
    offsets = [(u*w + j*d*inv) % n for j in range(w) for u in range(d)]
    assert sorted(offsets) == list(range(n))
    return offsets


def verify_shape(a,b):
    x, y = index(a,b), index(b,a)
    n = a*b
    # Bilinear expansion. X = x[1]*j + x[a]*s,
    # Y = y[1]*q + y[b]*r modulo n.
    assert x[1]*y[b] % n == b
    assert x[a]*y[1] % n == a
    assert x[1]*y[1] % n == x[a]*y[b] % n == 0
    assert all((x[s*a+j]-x[1]*j-x[a]*s) % n == 0
               for s in range(b) for j in range(a))
    assert all((y[r*b+q]-y[1]*q-y[b]*r) % n == 0
               for r in range(a) for q in range(b))


def cost(d):
    h = d // 2
    return 10*h, 2*h, 4*h*h-2*h


radices = range(3,32,2)
for d in radices:
    verify_radix(d)
writer = csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['n','a','b','add','mul','fma','ops','flops'])
for a in radices:
    for b in radices:
        if gcd(a,b) == 1:
            verify_shape(a,b)
            add,mul,fma = [b*x+a*y for x,y in zip(cost(a),cost(b))]
            writer.writerow([a*b,a,b,add,mul,fma,add+mul+fma,add+mul+2*fma])
