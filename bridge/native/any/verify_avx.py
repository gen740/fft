"""Independent integer phase, digit-order and scalar counts of the AVX menu.
Checks the intended algebra before rounding. C++ source guards supplement
the basis test. They are not a proof of machine-code equivalence.
"""
from functools import lru_cache
from pathlib import Path
import math
import verify_power as power

if not __debug__:
    raise SystemExit('enable assertions')

@lru_cache(None)
def guards():
    body=''.join((Path(__file__).parent/'x86_64/avx1024.cpp').read_text().split())
    for piece in (
        '4.0*p*(k+lane(j))/period', '(a-m)*(std::numbers::pi*0.5)',
        'Packed&&(j==1||j==2)?3-j:j', 'vdupq_n_f64(K==1?c:s)',
        'vdupq_n_f64(K==1?s:c)', 'phase16<2*K>(c[K])',
        'phase16<K>(b[K]),u=phase16<3*K>(d[K])',
        'autop=add(t,u),q=sub(t,u);', 'y[K+4]={h.r-q.i,h.i+q.r};',
        'IO::factors(4*s,128)', 'IO::factors(4*k,1024)',
        'IO::load(src,p+8*q+64*j)', 'buf[s+4*t][p+a]=y[t]',
        'IO::store(dst,4*k+128*u,y[u])',
        'factor[i-1]=IO::root(i,k,n)', 'IO::root(1,k,n),b=IO::root(3,k,n)',
        'w=IO::root(2,k,n);t1=a.i/a.r;t3=b.i/b.r;ratio=b.r/a.r;d=a.r;',
        'b=shear(read(1),t1),c=rotate(read(2),w),e=shear(read(3),t3)',
        'u=plus(b,e,ratio),v=minus(b,e,ratio);Ziv{-v.i,v.r};',
        'return{plus(p,u,d),plus(q,iv,d),minus(p,u,d),minus(q,iv,d)};',
        'returnscaled8(read,c);','c=IO::factors(k,n)',
        'table[k].templatesetup<IO>(4*k,span*R)',
        'pos=pos*radix+j%radix;', 'j/=radix;', 'offset[r]=pos*(first/4);',
        'IO::load(src,r+j*rows,n)', 'buf[offset[r+a]+s]',
        'returnbase[step*i];', 'IO::store(dst,4*(k+i*step),y[i],n)',
        'elsebase[step*i]=y[i];',
    ):
        assert piece in body,piece
    # The same permutation is applied to sample and phase lanes. Unpacks
    # interleave pairs inside 128-bit halves, followed by a half exchange.
    for lane in ([0,1,2,3],[0,2,1,3]):
        for i in range(4):
            assert lane[lane[i]]==i
        rows=[[(p,s) for p in lane] for s in lane]
        got={}
        for parity in (0,1):
            lo=[rows[b][p] for p in (parity,2+parity) for b in (0,1)]
            hi=[rows[b][p] for p in (parity,2+parity) for b in (2,3)]
            for j in (0,2):
                got[lane[j+parity]]=lo[j:j+2]+hi[j:j+2]
        assert got=={p:[(p,s) for s in lane] for p in range(4)}
    # For an odd digit p, the shear is (d_p + i s_p)/d_p. A branch
    # carries the exponents of (d1,d3) missing from its true value.
    # Multiplication by d3/d1 and then d1 must restore both odd inputs.
    for p in (1,3):
        missing=(1,0) if p==1 else (0,1)
        inserted=(0,0) if p==1 else (-1,1)
        assert (inserted[0]+1,inserted[1])==missing
    # Fourier coefficients of p,q, u,v after restoring scale, written
    # as exponents of i. Index 2 rotates independently before the butterfly.
    for k,row in enumerate(((0,0,0,0),(0,1,2,3),(0,2,0,2),(0,3,2,1))):
        assert row==tuple(k*p%4 for p in range(4))

@lru_cache(None)
def check_fixed(n,name):
    """Check physical row and lane locations separately from the stage costs."""
    body=''.join((Path(__file__).parent/'x86_64/avx_tuned.hpp').read_text().split())
    def require(*pieces):
        for piece in pieces:
            assert piece in body,piece
    if name.startswith('Flat/'):
        assert n==1024 and name in ('Flat/4/R8/S4/R8','Flat/8/S4/S4/R8')
        require('D=Packed?4:-8,E=4,F=-8;', 'IO::load(src,p+32*q+(1024/B)*j)',
                'buf[s+j*(B/4)][p+a]=y[j]', 'returnbuf[k][l+P*j];',
                'row[t][l]=y[t]', 'returnrow[t][l];',
                'setup<IO>(4*s,32)', 'setup<IO>(4*k,32*R)',
                'setup<IO>(4*k+32*t,1024)', 'IO::store(dst,4*k+32*t+32*R*u,y[u])')
        B=int(name.split('/')[1])
        R,P=4,8
        for i in range(n):
            j,row=divmod(i,n//B)
            q,p=divmod(row,32)
            a,l=divmod(p,P)
            for m in range(n):
                u,lo=divmod(m,32*R)
                t,k=divmod(lo,32)
                w,s=divmod(k,B)
                assert (s//4+w*(B//4),s%4,p)==(k//4,k%4,l+P*a)
                # Expand all four phase contributions in 1/1024 turns.
                phi=j*s*(n//B)+32*q*k+(32//R)*a*lo+l*m
                assert (i*m-phi)%n==0
        return
    assert n==65536 and name in ('Big2/16/S8/S4/S8/S4/S4','Big4/16/S8/S4/S8/S4/S4')
    require('R=16,Q_=8,B_=4,C_=8,D_=4,E_=4,T=Packed?2:4;',
            'IO::load(src,a+A*(b+B*(q+Q*r)),N)', 'panel[l][b][s+H*u]=x[u]',
            'dst[k/T+h*(H*Q/T)][a%Rows+l][k%T]=x[h]',
            'setup<IO>(4*k,R*Q)', 'setup<IO>(4*k,M)', 'setup<IO>(4*k,M*C)',
            'setup<IO>(4*k+M*j,M*C*D)', 'setup<IO>(4*k+M*(j+C*t),N)',
            'returnwork[c].buf[g][k/T][k%T];', 'slab[j][k]=x[j]',
            'returnslab[j][k+E*T*d];', 'tile[t][k]=x[t]', 'returntile[t][s+T*e];',
            'IO::store(dst,4*(g*T+s)+M*(j+C*(t+D*v)),x[v],N)')
    T=int(name[3])
    R,Q,B,C,D,E=16,8,4,8,4,4
    M,A=R*Q*B,C*D*E
    # All 65536 scalar positions in the padded plane, including lane order.
    locations=set()
    for a in range(A):
        c,row=divmod(a,D*E)
        d,e=divmod(row,E)
        for x in range(M):
            h,k=divmod(x//4,R*Q//4)
            site=(c,k//T+h*(R*Q//(4*T)),(a//4*4)%(D*E)+a%4,k%T,x%4)
            g,s=divmod(x//4,T)
            assert site==(c,g,row,s,x%4)
            assert row*T+s==e*T+s+E*T*d
            locations.add(site)
    assert len(locations)==n
    # The exponent is bilinear in the two digit vectors. Test every input
    # against each unit output digit and enumerate the output addresses.
    out=set()
    for m in range(n):
        high,x=divmod(m,M)
        v,t=divmod(high//C,D)
        j=high%C
        out.add(4*(x//4)+x%4+M*(j+C*(t+D*v)))
    assert out==set(range(n))
    for i in range(n):
        z,a=divmod(i,A)
        r,q=divmod(z//B,Q)
        b=z%B
        c,row=divmod(a,D*E)
        d,e=divmod(row,E)
        for m in (1,R,R*Q,M,M*C,M*C*D):
            phi=(r*(m%R)*(n//R)+q*(m%(R*Q))*(n//(R*Q))+b*(m%M)*A+
                 c*(m%(M*C))*D*E+d*(m%(M*C*D))*E+e*m)
            assert (i*m-phi)%n==0


@lru_cache(None)
def cost(n,name):
    guards()
    plain,scaled=power.check_tiled()
    if name.startswith(('Flat/','Big2/','Big4/')):
        check_fixed(n,name)
        # Blocking changes the locations of temporaries, not stage arithmetic.
        return cost(n,'AVX4/'+name.split('/',1)[1])
    if name=='AVX1024':
        assert n==1024
        power.check_shape(1024,8,1,8,16,0,0)
        return cost(n,'AVX4/16/S8/S8')
    tag,first,*stages=name.split('/')
    assert tag=='AVX4' and first in ('4','8','16')
    radices=[int(first),*(int(s[1:]) for s in stages)]
    assert math.prod(radices)==n and n%4==0
    # Input digits a_j have weights N/L_j, output digits b_j have
    # weights L_(j-1), L_j being the prefix product. The stage j adds
    # a_j * (sum_{h<=j} b_h L_(h-1))/L_j turns. Check every coefficient.
    span=[1]
    costs=[plain[radices[0]]]
    for i,r in enumerate(radices):
        l=span[-1]
        span.append(l*r)
        if not i:
            continue
        s=stages[i-1]
        assert s in ('S4','S8','R2','R4','R8')
        if s=='S8':
            power.check_stage(8,l)
            value=scaled
        elif s=='S4':
            for p in (1,3):
                assert all((p*k)%(2*l)!=l for k in range(l))
            # Digit two, two shears, two odd sums and four output merges.
            value=(4,2,2+2*2+2*2+4*2)
        else:
            a,b,c=(4,0,0) if r==2 else plain[r]
            value=(a,b+2*(r-1),c+2*(r-1))
        costs.append(value)
    for i in range(len(radices)):
        for j in range(len(radices)):
            product=(n//span[i+1])*span[j]
            assert (product-(product if j<=i else 0))%n==0
    for row in range(n//radices[0]):
        pos=0
        j=row
        for r in radices[:0:-1]:
            pos=pos*r+j%r
            j//=r
        assert j==0
        # Read back each digit in memory order and reconstruct the input.
        assert sum((pos//(span[i]//radices[0])%r)*(n//span[i+1])
                   for i,r in enumerate(radices) if i)==row
    return tuple(sum(t[i]*(n//r) for r,t in zip(radices,costs)) for i in range(3))


if __name__=='__main__':
    import csv,sys
    assert cost(1024,'AVX1024')==(9984,1536,14848)
    seen=set()
    for folder in map(Path,sys.argv[1:]):
        for file,col in [('plans','plan'),('history','implementation')]:
            with (folder/(file+'.csv')).open() as f:
                for r in csv.DictReader(f):
                    name=r[col]
                    if name.startswith(('Flat/','Big2/','Big4/')):
                        n=int(r['n'])
                        cost(n,name)
                        seen.add((n,name))
                        continue
                    if 'AVX' not in name:
                        continue
                    name=name[name.index('AVX'):]
                    n=1024 if name=='AVX1024' else math.prod(int(d.lstrip('SR')) for d in name.split('/')[1:])
                    cost(n,name)
                    seen.add((n,name))
    print('Checked four-lane control and',len(seen),'distinct AVX schedules from the archives')
