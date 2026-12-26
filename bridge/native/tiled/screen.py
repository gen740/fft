"""Compile a small candidate batch and test with independent direct DFT and local optimized controls."""
from pathlib import Path
import subprocess,tempfile,statistics,sys,csv,os
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from diamond_cpu import locate
fft=HERE.parents[2]/'native'
def build(name,cases,seed,rounds=7,ms=2.5,*,force_inline=True):
    txt=(fft/'bench.cpp').read_text()
    txt=txt.replace('#include "tile.hpp"','#include "fft1024.hpp"\n#include "plan.hpp"\n#include <memory>')
    a,b=txt.index('    #define T8'),txt.index('    auto vd=')
    body='''    fmafft::FFT1024 old;
    methods.push_back({"old",[&]{old.transform(data,data+n,dest,dest+n);}});
    fmafft::FFT1024AllDiamond oldall;
    methods.push_back({"oldall",[&]{oldall.transform(data,data+n,dest,dest+n);}});
'''
    for j,s in enumerate(cases):
        body+=f'    auto v{j}=std::make_unique<tiled::Plan<{s}>>(); methods.push_back({{"{s.replace(",","_")}",[&]{{v{j}->transform(data,data+n,dest,dest+n);}}}});\n'
    txt=txt[:a]+body+txt[b:]
    inc=locate("FFTW_INCLUDE","*-fftw-double-3.3.11-dev/include/fftw3.h")
    lib=locate("FFTW_LIBRARY","*-fftw-double-3.3.11/lib/libfftw3.dylib")
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        if not force_inline:
            header=(HERE/'plan.hpp').read_text()
            header=header.replace('<int Shift>() __attribute__((always_inline))','<int Shift>()')
            header=header.replace('static __attribute__((always_inline)) inline Z phase_apply','static inline Z phase_apply')
            (tmp/'plan.hpp').write_text(header)
        p=tmp/'screen.cpp'
        p.write_text(txt)
        exe=tmp/'test'
        subprocess.run(['clang++','-std=c++20','-O3','-ffp-contract=off','-mcpu=native','-Wno-deprecated-declarations','-I'+str(HERE),'-I'+str(fft),'-I'+inc,'-L'+lib,p,'-lfftw3','-framework','Accelerate','-o',exe],check=True)
        raw=subprocess.check_output([exe,str(seed),str(rounds),str(ms)],env=dict(os.environ,VECLIB_MAXIMUM_THREADS="1"),text=True)
    directory=Path(os.environ.get('TILED_RESULTS',HERE))
    directory.mkdir(exist_ok=True,parents=True)
    path=directory/(name+'.csv')
    path.write_text('seed,round,slot,method,loops,ns,error\n'+raw)
    with path.open() as f:
        d={}
        for row in csv.DictReader(f):
            d.setdefault(row['method'],{})[row['round']]=float(row['ns'])
    median=statistics.median
    with path.with_suffix('.summary.csv').open('w') as out:
        print('method,median_ns,paired_speed_old,paired_speed_fftw,wins_over_old',file=out)
        for k,vals in sorted(d.items(),key=lambda x:median(x[1].values())):
            ab=[d['old'][j]/v for j,v in vals.items()]
            fb=[d['fftw'][j]/v for j,v in vals.items()]
            print(k,round(median(vals.values()),3),round(median(ab),5),round(median(fb),5),sum(x>1 for x in ab),file=out,sep=',')
    print(path.with_suffix('.summary.csv').read_text(),flush=True)

if __name__=='__main__':
    variants=['8,8,16','8,16,8','16,8,8']
    first=[f'{layout},{a},{b},{c}' for layout in variants for a in range(2) for b in range(2) for c in range(2)]
    first+=['8,4,32,1,1,1','4,8,32,1,1,1','32,4,8,1,1,1','4,16,16,1,1,1']
    build('basic',first,61701)
