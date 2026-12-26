"""Standalone native lowering helpers for this FFT comparison."""
import io, os, re, subprocess, sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from diamond_emit import Network, Emit
from program import numerical
FIELDS="n,b,seed,round,slot,method,ops,loops,ns,error,setup_ms".split(",")
def locate(env,pattern):
    if os.environ.get(env):
        return os.environ[env]
    found = sorted(Path("/nix/store").glob(pattern))
    if not found:
        raise SystemExit("provide "+env+" as a directory")
    return str(found[0].parent)

def source(m,name):
    buf=io.StringIO()
    assert name == "tree"
    e=Emit(Network(m,rot=True,tree=True),out=buf)
    e.build()
    constants=[1.]
    ops=[]
    output={}
    for line in buf.getvalue().splitlines()[1:]:
        op,*args=line.split()
        v=list(map(int,args))
        if op=="C":
            constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
        elif op=="D":
            constants.append(constants[v[0]]+constants[v[1]])
        elif op=="F":
            x,y,k=v
            ops.append((x,y,constants[k]))
        elif op=="Y":
            j=len(output)//2
            output[v[0]]=j
            output[v[1]]=j+(1<<m)
        else:raise ValueError(op)
    assert len(output)==2<<m and len(ops)==e.unity+e.fma
    return output,ops

def sign_program(m,output,ops,solver):
    size=(2<<m)+len(ops)
    def evaluate(sign):
        neg={j for j in output if sign[j]<0}
        for j,(u,v,c) in enumerate(ops,(2<<m)+1):
            if sign[j]*sign[abs(u)]*(1 if u>0 else -1)<0:neg.add(abs(u))
        return len(neg)
    original=[1]*((2<<m)+1)
    for j,(u,v,c) in enumerate(ops,(2<<m)+1):
        original.append(1 if j in output else original[abs(u)]*(1 if u>0 else -1))
    if solver is None:return original,evaluate(original)
    raw=f"{2<<m} {size} {len(output)}\n"
    raw+=" ".join(str(u) for u,v,c in ops)+"\n"
    raw+=" ".join(map(str,output))+"\n"
    optimum,bits=subprocess.check_output([solver],input=raw,text=True).split()
    updated=[1]+[1 if k=="0" else -1 for k in bits]
    assert len(updated)==size+1 and all(x==1 for x in updated[:(2<<m)+1])
    assert evaluate(updated)==int(optimum)<=evaluate(original)
    return updated,int(optimum)

def emit_signed(m,name,out,output,ops,signs,negs):
    n=1<<m
    print('#include <arm_neon.h>\n#include <cmath>',file=out)
    for b in (1,2):
        print(f'extern "C" __attribute__((noinline)) void {name}{b}(const double *__restrict src, double *__restrict dst){{',file=out)
        for k in range(2*n):
            i=k//2+(k%2)*n
            expr=f"src[{i}]" if b==1 else f"vld1q_f64(src+{2*i})"
            print(f"const auto x{k+1}={expr};",file=out)
        for j,(u,v,c) in enumerate(ops,2*n+1):
            su=signs[abs(u)]*(-1 if u<0 else 1)
            sv=signs[abs(v)]*(-1 if v<0 else 1)
            z=signs[j]
            x,y=f"x{abs(u)}",f"x{abs(v)}"
            x=("-" if su*z<0 else "")+x
            neg=sv*z<0
            if c==1:
                expr=x+("-" if neg else "+")+y
            elif b==1:
                expr=f'std::fma({"-" if neg else ""}{y},{c.hex()},{x})'
            else:
                expr=f'{"vfmsq" if neg else "vfmaq"}_n_f64({x},{y},{c.hex()})'
            print(f"const auto x{j}={expr};",file=out)
            if j in output:
                i=output[j]
                final=("-" if signs[j]<0 else "")+f"x{j}"
                code=f"dst[{i}]={final};" if b==1 else f"vst1q_f64(dst+{2*i},{final});"
                print(code,file=out)
        print("}",file=out)
    return len(ops),negs

def scan(path,name,b):
    reading=False
    c=Counter()
    for line in path.read_text().splitlines():
        if line.startswith(f"_{name}{b}:"):reading=True
        if not reading:continue
        if ".cfi_endproc" in line:break
        hit=re.match(r"^\s+([a-z]+)(\.\w+)?\s",line)
        if not hit:continue
        op=hit.group(1)
        c["ins"]+=1
        c["fma"]+=op in ("fmadd","fmsub","fnmadd","fnmsub","fmla","fmls")
        c["add"]+=op in ("fadd","fsub")
        c["neg"]+=op=="fneg"
        c["load"]+=op.startswith("ld")
        c["store"]+=op.startswith("st")
        c["spill"]+="Spill" in line or "Reload" in line
    assert c["ins"] and c["fma"]+c["add"]
    return [c[k] for k in ("ins","fma","add","neg","load","store","spill")]
