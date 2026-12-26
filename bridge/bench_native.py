"""Lower verified ABFMA to native code using the existing benchmark's sign policy."""
import csv, os, subprocess, gzip, tempfile, statistics, hashlib
from pathlib import Path
from run import ROOT
from diamond_cpu import locate, source, sign_program, emit_signed, scan, FIELDS, numerical
from collections import defaultdict

def program(m):
    n=1<<m
    content=gzip.decompress((ROOT/f'results/{n}.slp.gz').read_bytes())
    with (ROOT/'results/counts.csv').open() as f:
        row=next(v for v in csv.DictReader(f) if int(v['n'])==n)
    assert hashlib.sha256(content).hexdigest()==row['slp_sha256']
    operations=[]
    out={}
    constants=[1.]
    for line in content.decode().splitlines()[1:]:
        tag,*args=line.split()
        v=list(map(int,args))
        if tag=='C':constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
        elif tag=='D':constants.append(constants[v[0]]+constants[v[1]])
        elif tag=='F':operations.append((v[0],v[1],constants[v[2]]))
        elif tag=='Y':
            k=len(out)//2
            out[v[0]]=k
            out[v[1]]=k+n
        else:raise ValueError(tag)
    assert len(out)==2*n and len(operations)==int(row['flaps'])
    return out,operations

def compile_pair(tmp,folder):
    inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
    lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
    opt=['clang++','-std=c++20','-O3','-ffp-contract=off','-mcpu=native','-Wall','-Wextra']
    m=10
    header=[f'static constexpr unsigned m={m};',
            'struct Variant {const char* name;unsigned ops,batch; void(*code)(const double*,double*);};']
    objects=[]
    entries=[]
    with (folder/'native_asm.csv').open('w') as f:
        asm=csv.writer(f,lineterminator='\n')
        asm.writerow('n,b,method,ops,ins,fma,add,neg,load,store,spill'.split(','))
        for name,(out,ops) in [('tree',source(m,'tree')),('bridge',program(m))]:
            path=tmp/(name+'.cpp')
            with path.open('w') as g:
                emit_signed(m,name,g,out,ops,*sign_program(m,out,ops,None))
            obj=path.with_suffix('.o')
            a=path.with_suffix('.s')
            subprocess.run([*opt,'-S',path,'-o',a],check=True)
            for b in (1,2):
                header.append(f'extern "C" void {name}{b}(const double*,double*);')
                entries.append(f'{{"{name}",{len(ops)},{b},{name}{b}}}')
                asm.writerow((1<<m,b,name,len(ops),*scan(a,name,b)))
            subprocess.run(['clang++','-c',a,'-o',obj],check=True)
            objects.append(obj)
    header.append('Variant variants[]={'+','.join(entries)+'};')
    (tmp/'variants.hpp').write_text('\n'.join(header)+'\n')
    exe=tmp/'run'
    subprocess.run([*opt,'-I'+str(tmp),'-I'+inc,'-L'+lib,'-Wno-deprecated-declarations',
                    ROOT.parent/'diamond_cpu.cpp',*objects,'-lfftw3','-framework','Accelerate','-o',exe],check=True)
    return exe

def bench(folder):
    raw=folder/'native_rows.csv'
    with tempfile.TemporaryDirectory() as td,raw.open('w') as f:
        exe=compile_pair(Path(td),folder)
        f.write(','.join(FIELDS)+'\n')
        for seed in (42601,42607,42611):
            for b in (1,2):
                f.write(subprocess.check_output([exe,str(seed),str(b),'17','5'],text=True,
                        env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1')))
    data=defaultdict(dict)
    with raw.open() as f:
        for r in csv.DictReader(f):
            data[r['b'],r['method']][r['seed'],r['round']]=float(r['ns'])
    with (folder/'native.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['n','batch','name','samples','median_ns','q1_ns','q3_ns','median_tree_over_this','wins_over_tree'])
        for (b,name),v in sorted(data.items()):
            ratio=[data[b,'tree'][k]/x for k,x in v.items()]
            q=statistics.quantiles(v.values(),n=4)
            out.writerow((1024,b,name,len(v),q[1],q[0],q[2],statistics.median(ratio),sum(x>1 for x in ratio)))
if __name__=='__main__':bench(ROOT/'results')
