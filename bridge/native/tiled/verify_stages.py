"""Exact coefficient checks for all twiddle masks in ../stages.hpp."""
import re
from pathlib import Path
from verify import constants, validate_trace

def check_stage(mask, text):
    # v[j] represents the literal expression from setup. Check every v read.
    setup,code = text.split('run(Get get) const {')
    assert 'for(int p=1;p<8;p++)z[p]=tiled::Fast1024::coefficient(p,k,n);' in setup
    length=int(re.search(r'  V v\[(\d+)\];',setup)[1])
    values=re.findall(r'    v\[(\d+)\]=([^;]+);',setup)
    assert [int(j) for j,_ in values]==list(range(length))
    entries={f'v[{j}]':v for j,v in values}
    assert set(entries)==set(re.findall(r'v\[\d+\]',code))
    scale={}
    count=[0,0,14]
    for p in range(8):
        i=2*p+1
        assert f'    const Z a{p}=get({p});' in code
        target=re.search(rf'    const V x{i}=([^;]+);',code)[1]
        value=re.sub(r'v\[\d+\]',lambda m:entries[m[0]],target)
        if p==0:
            assert value=='a0.r,x2=a0.i'
            scale[1]=scale[2]=0
            continue
        scaled=f'z[{p}].i/z[{p}].r' in value
        if p==4:assert not scaled
        else:assert scaled==bool(mask&(1<<(p-1-(p>4))))
        if scaled:
            assert all((4*p*k)%(2*n)!=n for n in (128,1024) for k in range(n//8))
        else:
            count[1]+=2
        scale[i]=scale[i+1]=p if scaled else 0
        multiplier='' if scaled else f'*z[{p}].r'
        angle=f'z[{p}].i'+(f'/z[{p}].r' if scaled else '')
        assert value==(f'vfmsq_f64(a{p}.r{multiplier},a{p}.i,{angle}),'
                       f'x{i+1}=vfmaq_f64(a{p}.i{multiplier},a{p}.r,{angle})')
    # Translate every remaining table reference to a tuple (algebraic c, num, den).
    trace='    const V x17='+code.split('    const V x17=')[1]
    factors={}
    for index in set(re.findall(r'v\[\d+\]',trace)):
        coefficient,num,den=re.fullmatch(
            r'(?:(0x[0-9a-f.p+\-]+)\*)?(?:z\[(\d+)\]\.r|vdupq_n_f64\(1\.\))(?:/z\[(\d+)\]\.r)?',
            entries[index]).groups()
        c=constants[coefficient] if coefficient else {0:1}
        factors[int(index[2:-1])]=c,int(num or 0),int(den or 0)
    trace=trace.replace('v[','tab.f[')
    counts=validate_trace(8,trace,factors,scale,count,f'Stage{mask}')
    assert sum(counts)==75-2*mask.bit_count()

if __name__=='__main__':
    file=Path(__file__).resolve().parent.parent/'stages.hpp'
    stages=file.read_text().split('template<> struct Stage<')[1:]
    assert len(stages)==64
    print('kernel,add,mul,fma,ops,flops')
    for mask,text in enumerate(stages):
        assert text.startswith(str(mask)+'>{')
        check_stage(mask,text)
