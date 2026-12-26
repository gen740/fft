"""Exact small matrices and integer phase identities for both 65536 plans.
Read emitted NEON, independent of the lowering, search and floating-point tests."""
from pathlib import Path
from itertools import product
import textwrap
HERE=Path(__file__).resolve().parent
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location('check_tiled',HERE.parent/'tiled/verify.py')
vt=module_from_spec(spec)
spec.loader.exec_module(vt)
assert __debug__

def trace(code,n,kind):
    part=code.split(f'if constexpr(K=={kind} && N=={n}) {{')[1].split('\n    }')[0]
    for j in range(n):
        assert f'const Z a{j}=read({j});' in part
        for k,z in enumerate('ri'):
            assert f'const V x{2*j+1+k}=a{j}.{z};' in part
    return vt.validate_trace(n,textwrap.indent(textwrap.dedent(part),'    '),{},
                             dict.fromkeys(range(1,2*n+1),0),[0,0,0],
                             ('bridge' if kind==1 else 'diamond')+str(n))

def source_shapes():
    # Bind the hand-written integer proof below to the specialized plan's
    # read/write indices and phase construction. This is a source guard,
    # not a C++ parser or a compiler correctness proof.
    def contains(path,*pieces):
        code=''.join((HERE/path).read_text().split())
        for fragment in pieces:
            assert ''.join(fragment.split()) in code,fragment
    contains('../../cpu_four.hpp',
             'Z{{__cospi((2.*j*k)/n),__cospi((2.*j*(k+1))/n)},'
             '{__sinpi((2.*j*k)/n),__sinpi((2.*j*(k+1))/n)}}')
    contains('../../cpu_tile.hpp',
             'return {vfmsq_f64(a.r*b.r,a.i,b.i),vfmaq_f64(a.i*b.r,a.r,b.i)};',
             'Z x=plus(a,c), y=plus(b,d), p=minus(a,c), q=minus(b,d);'
             'return {plus(x,y),{{p.r-q.i},{p.i+q.r}},minus(x,y),{{p.r+q.i},{p.i-q.r}}};',
             'return {vzip1q_f64(a.r,b.r),vzip1q_f64(a.i,b.i)};',
             'return {vzip2q_f64(a.r,b.r),vzip2q_f64(a.i,b.i)};')
    contains('next/plan.hpp',
             'using Scaled65536=fused::Plan<1,1,0,1,4>;',
             'Stage<2,8,Q> first;Stage<4,128,B> mid;Stage<2,4096,C> last;',
             'int q=o/8,p=2*(o%8);','return load(r,i,p+16*(b+32*(q+16*j)));',
             'x[p][q][k/2]=low(y[k],y[k+1]);x[p+1][q][k/2]=high(y[k],y[k+1]);',
             'auto y=first.eval(s,[&](int q){return x[j][q][s];});',
             'panel[j][b*Row+t*4+s]=y[t];',
             'auto y=mid.eval(k,[&](int b){return panel[j][b*Row+k];});',
             'phase[p][k/2]=phase_pair(G*L,p,k);',
             'tab[p][k/2]=factors8([&](int d){return phase_pair(N*L,d,k+L*p);});',
             'auto z=read(d+8*g);return g?mul(z,phase[g][k]):z;',
             'auto x=v(0),y=v(1);u[d]={plus(x,y),minus(x,y)};',
             'u[d]=f4(v(0),v(1),v(2),v(3));',
             'auto y=scaled8([&](int d){return u[d][p];},tab[p][k]);',
             'out[p+t*G]=y[t];','phase[t][k/2]=phase_pair(N*L,t,k);',
             'if constexpr(C==0)z=mul(z,last.phase[j][64*h+k]);panel[j][h*Row+k]=z;',
             'return panel[c][(base/64)*Row+j];',
             'if constexpr(C==0)return kernel<1,16>(read);',
             'rows[v][j]=y[v];','store(ro,io,v*4096+2*(base+j),rows[v][j]);')
    contains('plan.hpp',
             'using FFT65536=Plan<1,16,32,16,8,16,64,11,1,16,true,8,false,false,6,true,1>;',
             'first[q][k/2]=phase_pair(L,q,k);','middle[b][k/2]=phase_pair(M,b,k);',
             'lo[a*(M/2)+k/2]=phase_pair(N,a,k);',
             'return load(r,i,a+p+A0*(b+B*(q+Q*j)));','return q==0?v:mul(v,first[q][s]);',
             'panel[j][b*Row+t*(R/2)+s]=y[t];',
             'return b==0?v:mul(v,middle[b][k]);',
             'if constexpr(B==32)return middle32<Middle,Kind>(read);',
             'if constexpr(Early)z=rotate(z,t,s);',
             'if constexpr(Reuse)panel[t][h*Row+k]=z;',
             'if constexpr(Reuse)z=panel[c][(base/Block)*Row+j];',
             'store(ro,io,v*M+2*(base+j),rows[v][j]);')
    contains('k32.inc',
             'u[d]=kernel<0,4>([&](int j){return read(8*j+d);});',
             '((z[D]=rot<D*K>(u[D][K])),...);',
             'auto y=kernel<Mode==6?Kind:0,8>([&](int d){return z[d];});',
             'out[4*j+K]=y[j];')

def check_phases():
    # A column coefficient is exp(2*pi*i*exponent/65536).
    # The exponent is bilinear in independent input and output digits.
    # For each input, test a basis of the four output digits.
    for x in range(65536):
        a,b,q,r=x%16,x//16%32,x//512%16,x//8192
        for s,t,h,v in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)):
            k=s+8*t+128*h
            y=k+4096*v
            e=8192*r*s+512*q*s+4096*q*t+16*b*(s+8*t)+2048*b*h+a*k+4096*a*v
            assert (e-x*y)%65536==0
    # Input digit d+8*g, output digit p+G*w, pre-phase k/(8*G*L).
    # First stage on g, residual phase feeding scaled8 on d. This is
    # also the direct 4x8 decomposition in the first plan when k=0.
    for G,L in ((2,8),(4,128)):
        n=8*G*L
        for z in range(n//8):
            for d in (1,2,3,5,6,7):
                assert 4*d*z%(2*n)!=n  # scaled8 never divides by zero
        for d,g,k,p,w in product(range(8),range(G),range(L),range(G),range(8)):
            expected=(d+8*g)*(k+L*(p+G*w))
            observed=8*g*k+8*L*g*p+d*(k+L*p)+G*L*d*w
            assert (observed-expected)%n==0
    # Paired slots map bijectively to the 65536 natural destinations.
    for pad in (1,4):
        addresses=set()
        output=set()
        for a,h,k in product(range(16),range(32),range(64)):
            addresses.add(a*(32*(64+pad)+8)+h*(64+pad)+k)
            for lane in (0,1):output.add(a*4096+h*128+k*2+lane)
        assert len(addresses)==32768 and output==set(range(65536))

def total(*terms):
    return [sum(n*x[i] for n,x in terms) for i in range(3)]

def write(name,counts):
    print(name,*counts,sum(counts),sum(counts)+counts[2],sep=',')

def verify():
    source_shapes()
    check_phases()
    print('kernel,add,mul,fma,ops,flops')
    code=(HERE/'codelets.inc').read_text()
    b8,b16,d8,d16=[trace(code,n,kind) for kind in (1,2) for n in (8,16)]
    scaled=vt.validate(8,True)
    four=(16,0,0)
    ordinary=(0,2,2)
    diagonal=(2,2,0)
    # rot<d*p> in the 4x8 butterfly. Quarter turns and signs are wiring.
    phases=[(d*p)%8 for d,p in product(range(8),range(4))]
    diag=phases.count(4)
    generic=len(phases)-phases.count(0)-diag
    assert (diag,generic)==(4,16)
    plain8=total((2,four),(16,(1,0,0)),(2,diagonal))
    plain16=total((1,plain8),(2,four),(48,(1,0,0)),(2,diagonal),(4,ordinary))
    for name,eight,sixteen in [('FFT65536',b8,b16),('Diamond',d8,d16),('Ordinary',plain8,plain16)]:
        q=total((1,sixteen),(15,ordinary))
        b=total((8,four),(4,eight),(diag,diagonal),(generic+31,ordinary))
        c=total((1,sixteen),(16,ordinary))
        t=total((8192,eight),(4096,q),(2048,b),(4096,c))
        write(name,t)
        if name=='FFT65536':
            assert sum(t)==2998272
            raw=(b,c)
    q=total((8,(4,0,0)),(8,ordinary),(2,scaled))
    b=total((8,four),(24,ordinary),(4,scaled))
    for name,stage in [('ScaledQOnly',raw[0]),('Scaled65536',b)]:
        t=total((8192,b8),(4096,q),(2048,stage),(4096,raw[1]))
        write(name,t)
        if name=='Scaled65536':assert sum(t)==2920448

if __name__=='__main__':verify()
