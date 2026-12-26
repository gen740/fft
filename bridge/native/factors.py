"""Transport per-input scales through the exact length-8 SLP. No division at run time."""
from tiled.generate import load, sign_program
import sys
pins=(1,2,3,5,6,7)
def generate(mask,emit=True):
    physical={p for j,p in enumerate(pins) if mask>>j&1}
    ops,out=load(3)
    sign,_=sign_program(3,set(out),ops,None)
    scale=[0]+[p if p in physical else 0 for p in range(8) for _ in (0,1)]
    const=[]
    code=[]
    adds=fmas=muls=0
    def table(t):
        if t not in const:const.append(t)
        return f'v[{const.index(t)}]'
    for j in range(8):
        code.append(f'const Z a{j}=get({j});')
        x,y=f'a{j}.r',f'a{j}.i'
        if j:
            fmas+=2
            if j in physical:
                co='';si=table(f'z[{j}].i/z[{j}].r')
            else:
                muls+=2
                co='*'+table(f'z[{j}].r')
                si=table(f'z[{j}].i')
            x,y=f'vfmsq_f64({x}{co},{y},{si})',f'vfmaq_f64({y}{co},{x},{si})'
        code.append(f'const V x{2*j+1}={x},x{2*j+2}={y};')
    for w,(a,b,c) in enumerate(ops,17):
        x,y=abs(a),abs(b)
        u,v=scale[x],scale[y]
        scale.append(u)
        left=('-' if (a<0)^(sign[w]!=sign[x]) else '')+f'x{x}'
        neg=(b<0)^(sign[y]!=sign[w])
        f='vfmsq' if neg else 'vfmaq'
        if u==v and c==1:
            adds+=1
            expr=left+('-' if neg else '+')+f'x{y}'
        else:
            fmas+=1
            if u==v:expr=f'{f}_n_f64({left},x{y},{c.hex()})'
            else:
                ratio=f'z[{v}].r' if v else 'vdupq_n_f64(1.)'
                if c!=1:ratio=c.hex()+'*'+ratio
                if u:ratio+=f'/z[{u}].r'
                expr=f'{f}_f64({left},x{y},{table(ratio)})'
        code.append(f'const V x{w}={expr};')
    assert all(scale[w]==0 and sign[w]==1 for w in out)
    assert adds+muls+fmas==75-2*len(physical)
    if not emit:return adds,muls,fmas,len(const)
    print('template<> struct Stage<%d>{'%mask)
    print(f'  V v[{len(const)}];')
    print('  void setup(int k,int n){ Z z[8];')
    print('    for(int p=1;p<8;p++)z[p]=tiled::Fast1024::coefficient(p,k,n);')
    for t,s in enumerate(const):print(f'    v[{t}]={s};')
    print('  }')
    print('  template<class Get> __attribute__((always_inline)) A<8> run(Get get) const {')
    for s in code:print('    '+s)
    print('    return {'+','.join(f'Z{{x{a},x{b}}}' for a,b in zip(out[::2],out[1::2]))+'};')
    print('  }\n};')
if __name__=='__main__':
    print('// Generated inside namespace abfft by factors.py.\ntemplate<int> struct Stage;')
    for mask in (map(int,sys.argv[1:]) if sys.argv[1:] else range(64)):generate(mask)
