from pathlib import Path
import csv,os,sys,subprocess,tempfile,statistics
from collections import defaultdict
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from diamond_cpu import locate

def trial(plans,name,final=False,rounds=7,ms=4,seeds=(181331,)):
    with tempfile.TemporaryDirectory() as td:
        w=Path(td)
        spec=''.join(f'add<Plan<{",".join(map(str,p))}>>("{"_".join(map(str,p))}");\n' for p in plans)
        if final is True:
            spec="""add<FFT65536>("Bridge");
    add<Plan<1,16,32,16,8,16,64,11,2,16,true,8,false,false,6,true,1>>("Diamond");
    add<Plan<1,16,32,16,8,16,64,0,1,16,true,8,false,false,5,true,1>>("Ordinary");
    add<Plan<1,16,32,16,8,16,64,11,1,16,true,8,false,false,6,false,1>>("TwoBuffers");
"""
        (w/'variants.inc').write_text(spec)
        inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
        lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
        opt=['clang++','-std=c++20','-O3','-ffp-contract=off','-mcpu=native','-Wall','-Wextra','-I'+str(w),'-I'+inc,'-L'+lib,'-Wno-deprecated-declarations',HERE/'bench.cpp','-lfftw3','-framework','Accelerate','-o',w/'run']
        if final=='measure':opt.append('-DSURVEY')
        elif final:opt.append('-DFINAL')
        subprocess.run(opt,check=True)
        dest=HERE/(name+'.csv')
        with dest.open('w') as f:
            for j,seed in enumerate(seeds):
                lines=subprocess.check_output([w/'run',str(rounds),str(ms),str(seed)],env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1'),text=True)
                f.write(lines if not j else lines.split('\n',1)[1])
                f.flush()
    data=defaultdict(list)
    for r in csv.DictReader(dest.open()):data[r['name']].append(float(r['ns'])*1e-3)
    for p,t in sorted(data.items(),key=lambda x:statistics.median(x[1])):
        print(f'{p:40} {statistics.median(t):7.2f} {min(t):7.2f}')

def first():
    return [(d,c,b,q,r,w,16,mask,1,lo,early)
        for d,c,b,q,r,w,lo,early in [(8,8,8,8,16,4,64,0),(8,8,8,16,8,4,64,0),
             (8,8,16,8,8,4,64,0),(8,8,16,8,8,4,8,1),(8,8,16,8,8,4,64,1),
             (16,8,8,8,8,8,128,0),(8,16,8,8,8,8,128,0),(8,16,8,8,8,8,8,1),
             (8,4,8,16,16,2,32,0),(8,4,16,16,8,2,32,0)]
        for mask in (0,31,1)]
def second():
    return [(1,c,b,q,r,w,16,mask,1,lo,1)
        for c,b,q,r,w,lo in [(16,32,16,8,4,4),(16,16,16,16,4,4),(16,16,32,8,4,4),
             (16,32,8,16,4,4),(16,16,8,32,4,4),(32,16,16,8,4,8),(32,16,8,16,4,8),
             (32,8,16,16,4,8),(8,32,16,16,4,4),(8,16,32,16,4,4)]
        for mask in (0,sum(1<<j for j,x in enumerate((r,q,b,c)) if x<32),1 if r<32 else 2,8 if c<32 else 4)]
def third():
    return [(1,16,32,16,8,w,block,mask,1,4,1,4,small,flat)
        for w,flat in [(2,0),(4,0),(4,1),(8,0),(16,0)]
        for mask in (0,8)
        for small in (0,1)
        for block in (1,16)]
def fourth():
    return [(1,16,32,16,8,w,block,mask,1,lo,1,pad,0,0)
        for w,pad in [(8,4),(16,4),(16,8)]
        for mask in (8,9)
        for lo in (4,16)
        for block in (8,16,32)]
def fifth():
    return [(1,16,32,16,8,w,block,mask,kind,lo,1,pad,0,0)
        for w,pad,lo in [(8,4,4),(16,8,16)]
        for mask,kind in ((8,1),(9,1),(9,2),(0,1))
        for block in (32,64,128)]
def sixth():
    return [(1,16,32,16,8,w,64,9,1,lo,1,pad,0,0,mid)
        for w,pad,lo in [(8,4,4),(16,8,16),(16,4,16)]
        for mid in range(7)]
def seventh():
    return [(1,16,32,16,8,16,64,mask,kind,16,1,pad,0,0,mid)
        for pad in (8,16,32)
        for mask,kind in ((0,1),(9,1),(9,2),(11,1))
        for mid in (4,6,5)]
def eighth():
    return [(1,16,32,16,8,16,64,11,1,16,1,pad,0,0,mid,reuse,rpad)
        for reuse,pad,rpad in [(0,8,4),(0,8,8),(0,8,16),(1,4,4),(1,4,8),(1,8,4),(1,8,8),
                               (1,16,4),(1,16,8),(1,32,8),(1,8,1),(1,8,2)]
        for mid in (4,6)]

def report():
    rows=list(csv.DictReader((HERE/'holdout.csv').open()))
    with (HERE/'results.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('seed,name,rounds,median_us,p25_us,p75_us,median_this_over_bridge,bridge_wins,max_rel_vs_fftw,max_direct40,median_setup_ms'.split(','))
        for seed in sorted({r['seed'] for r in rows})+['all']:
            sub=[r for r in rows if seed=='all' or r['seed']==seed]
            times=defaultdict(dict)
            for r in sub:times[r['name']][r['seed'],r['round']]=float(r['ns'])*.001
            for name,v in times.items():
                records=[r for r in sub if r['name']==name]
                ratio=[x/times['Bridge'][k] for k,x in v.items()]
                q=statistics.quantiles(v.values(),n=4)
                out.writerow((seed,name,len(v),*(round(val,4) for val in (q[1],q[0],q[2],statistics.median(ratio))),
                              sum(z>1 for z in ratio),max(float(r['relerr']) for r in records),
                              max(float(r['sample']) for r in records),statistics.median(float(r['setup_ms']) for r in records)))
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='screen':
        for j,fn in enumerate([first,second,third,fourth,fifth,sixth,seventh,eighth]):
            trial(fn(),fn.__name__,final=False if j<3 else 'measure')
    else:
        trial([],'holdout',True,17,8,(809109,809111,809117))
        report()
