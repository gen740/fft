"""Compile verified straight-line recipes to scalar and two-lane kernels on Apple Silicon."""
from collections import Counter,defaultdict
import argparse
import csv
import io
import lzma
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

def locate(env,pattern):
    if os.environ.get(env):
        return os.environ[env]
    found=sorted(Path("/nix/store").glob(pattern))
    if not found:
        raise SystemExit("Set "+env+" to the containing directory")
    return str(found[0].parent)
from diamond_emit import Network,Emit
from fused import Fused
from program import numerical

HERE=Path(__file__).resolve().parent
MODES=("hand","tree")
FIELDS="n,b,seed,round,slot,method,ops,loops,ns,error,setup_ms".split(",")


def source(m,name):
    buf=io.StringIO()
    if name=="hand":
        e=Fused(m,out=buf)
    else:
        n=Network(m,rot=True,tree=name=="tree")
        q=None
        if name=="zero":q=bytearray(len(n.links))
        e=Emit(n,q,out=buf)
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


def emit(m,name,out,solver):
    base={"ordered":"tree","compact":"three"}.get(name,name)
    output,ops=source(m,base)
    signs,negs=sign_program(m,output,ops,solver if name!=base else None)
    return emit_signed(m,name,out,output,ops,signs,negs)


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


def compile_all(m,tmp,asm,solver,custom=None):
    inc=locate("FFTW_INCLUDE","*-fftw-double-3.3.11-dev/include/fftw3.h")
    lib=locate("FFTW_LIBRARY","*-fftw-double-3.3.11/lib/libfftw3.dylib")
    opt=["clang++","-std=c++20","-O3","-ffp-contract=off","-mcpu=native","-Wall","-Wextra"]
    text=[f"static constexpr unsigned m={m};",
          "struct Variant {const char* name;unsigned ops,batch; void(*code)(const double*,double*);};"]
    rows=[]
    objs=[]
    names=MODES+(("ordered","compact") if solver else ())
    if custom:names=("hand","ordered","compact",*custom)
    for name in names:
        p=tmp/(name+".cpp")
        with p.open("w") as f:
            if custom and name in custom:ops,negs=emit_signed(m,name,f,*custom[name])
            else:ops,negs=emit(m,name,f,solver)
        for b in (1,2):
            text.append(f'extern "C" void {name}{b}(const double*,double*);')
            rows.append(f'{{"{name}",{ops},{b},{name}{b}}}')
        src=p.with_suffix(".s")
        obj=p.with_suffix(".o")
        subprocess.run([*opt,"-S",p,"-o",src],check=True)
        for b in (1,2):
            info=[negs] if solver else []
            asm.writerow((1<<m,b,name,ops,*info,*scan(src,name,b)))
        subprocess.run(["clang++","-c",src,"-o",obj],check=True)
        objs.append(obj)
    text.append("Variant variants[]={"+",".join(rows)+"};")
    (tmp/"variants.hpp").write_text("\n".join(text)+"\n")
    exe=tmp/"run"
    subprocess.run([*opt,"-I"+str(tmp),"-I"+inc,"-L"+lib,"-Wno-deprecated-declarations",
                    HERE/"diamond_cpu.cpp",*objs,"-lfftw3","-framework","Accelerate","-o",exe],check=True)
    return exe


def summarize(raw,dest):
    values=defaultdict(dict)
    err=defaultdict(float)
    with lzma.open(raw,"rt") as f:
        for v in csv.DictReader(f):
            k=(int(v["n"]),int(v["b"]),v["method"])
            j=(int(v["seed"]),int(v["round"]))
            values[k][j]=float(v["ns"])
            err[k]=max(err[k],float(v["error"]))
    with dest.open("w") as f:
        t=csv.writer(f,lineterminator="\n")
        t.writerow(("n","b","method","runs","ns","max_rel",
                    *(k+"_"+s for k in ("hand","fftw","vdsp") for s in ("speed","wins"))))
        for key,z in sorted(values.items()):
            n,b,name=key
            row=[n,b,name,len(z),round(median(z.values()),3),err[key]]
            for ref in ("hand","fftw","vdsp"):
                other=values[n,b,ref]
                assert z.keys()==other.keys()
                ratios=[other[j]/z[j] for j in z]
                row.extend((round(median(ratios),4),sum(x>1 for x in ratios)))
            t.writerow(row)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("path",type=Path)
    p.add_argument("m",type=int,nargs="*")
    p.add_argument("--seeds",type=int,nargs="+",default=(91283,91291,91303))
    p.add_argument("--rounds",type=int,default=17)
    p.add_argument("--ms",type=float,default=3.)
    a=p.parse_args()
    a.path.mkdir(exist_ok=True)
    raw=a.path/"diamond_cpu_rows.csv.xz"
    if a.m:
        with TemporaryDirectory() as tmp,lzma.open(raw,"wt") as f,(a.path/"diamond_asm.csv").open("w") as g:
            f.write(",".join(FIELDS)+"\n")
            t=csv.writer(g,lineterminator="\n")
            extra=("requested_neg",) if None else ()
            t.writerow(("n","b","mode","ops",*extra,"ins","fma","add","neg","load","store","spill"))
            for m in a.m:
                print("compile",m,file=sys.stderr,flush=True)
                exe=compile_all(m,Path(tmp),t,None)
                for seed in a.seeds:
                    for b in (1,2):
                        cmd=[exe,str(seed),str(b),str(a.rounds),str(a.ms)]
                        f.write(subprocess.check_output(cmd,text=True,
                                env=dict(os.environ,VECLIB_MAXIMUM_THREADS="1")))
    summarize(raw,a.path/"diamond_cpu.csv")
