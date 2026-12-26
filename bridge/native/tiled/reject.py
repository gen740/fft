"""Negative controls mutate only an in-memory copy of the generated code."""
from contextlib import redirect_stdout
from io import StringIO
import verify

original=verify.program
header,body=original.split('struct Coeff8 {')
print('mutation,result')
for name,src,dst in [
    ('denominator','d[6]/d[2]','d[6]/d[1]'),
    ('angle','tab.t[p]=z.i/z.r','tab.t[p]=z.r/z.i'),
    ('input','vfmsq_f64(z1.r,z1.i','vfmaq_f64(z1.r,z1.i'),
    ('output','Z{x43,x45}','Z{x45,x43}'),
    ('factor','0x1.6a09e667f3bcdp-1','0x1.6a09e667f3bcdp+0'),
    ('dependency','x54,x37,tab.f[10]','x54,x36,tab.f[10]'),
]:
    assert src in body
    verify.program=header+'struct Coeff8 {'+body.replace(src,dst,1)
    try:
        with redirect_stdout(StringIO()):verify.validate(8,True)
    except AssertionError:
        print(name+',rejected')
    else:
        raise RuntimeError('undetected mutation '+name)
    finally:
        verify.program=original
