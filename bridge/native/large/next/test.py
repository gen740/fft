from pathlib import Path
import argparse,csv,os,sys,subprocess,tempfile,statistics,itertools
from collections import defaultdict
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from diamond_cpu import locate
def trial(folder,plans,name,final=False,rounds=7,ms=3,seeds=(183791,)):
    with tempfile.TemporaryDirectory() as td:
        w=Path(td)
        spec=''.join(f'add<fused::Plan<{",".join(map(str,p))}>>("{"_".join(map(str,p))}");\n' for p in plans)
        spec+='''add<FFT65536>("Bridge");
    add<Plan<1,16,32,16,8,16,64,0,1,16,true,8,false,false,5,true,1>>("Ordinary");
'''
        if final:
            spec+='''add<Plan<1,16,32,16,8,16,64,0,1,16,true,8,false,false,5,true,4>>("Ordinary4");
    add<Plan<1,16,32,16,8,16,64,11,2,16,true,8,false,false,6,true,4>>("Diamond4");
    add<Plan<1,16,32,16,8,16,64,11,1,16,true,8,false,false,6,true,4>>("Bridge4");
'''
        (w/'variants.inc').write_text(spec)
        inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
        lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
        opt=['clang++','-std=c++20','-O3','-ffp-contract=off','-mcpu=native','-Wall','-Wextra','-I'+str(w),'-I'+inc,'-L'+lib,'-Wno-deprecated-declarations','-include',HERE/'plan.hpp',HERE.parent/'bench.cpp','-lfftw3','-framework','Accelerate','-o',w/'run']
        if final:opt.append('-DFINAL')
        subprocess.run(opt,check=True)
        dest=folder/(name+'.csv')
        with dest.open('x') as f:
            for j,seed in enumerate(seeds):
                lines=subprocess.check_output([w/'run',str(rounds),str(ms),str(seed)],env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1'),text=True)
                f.write(lines if not j else lines.split('\n',1)[1])
                f.flush()
    data=defaultdict(list)
    for r in csv.DictReader(dest.open()):data[r['name']].append(float(r['ns'])*1e-3)
    for p,t in sorted(data.items(),key=lambda x:statistics.median(x[1])):
        print(f'{p:20} {statistics.median(t):7.2f} {min(t):7.2f}')
def mixed(folder):
    trial(folder,[(q,b,0,r,p) for q,b in ((2,0),(1,0),(1,1),(0,0),(2,1)) for r in (0,1) for p in (1,4)],'mixed',rounds=13,ms=5,seeds=(183811,))

def holdout(folder):
    # Chosen before final validation, all-Bridge candidate and Q-only control.
    trial(folder,[(1,1,0,1,4),(1,0,0,1,1)],'holdout',True,17,8,(853123,853141,853157))

def report(folder):
    with (folder/'holdout.csv').open() as raw:
        rows=list(csv.DictReader(raw))
    with (folder/'results.csv').open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('seed,name,rounds,median_us,p25_us,p75_us,median_this_over_fused,fused_wins,max_rel_vs_fftw,max_direct40,median_setup_ms'.split(','))
        for seed in sorted({r['seed'] for r in rows})+['all']:
            sub=[r for r in rows if seed=='all' or r['seed']==seed]
            times=defaultdict(dict)
            for r in sub:times[r['name']][r['seed'],r['round']]=float(r['ns'])*.001
            for name,v in times.items():
                records=[r for r in sub if r['name']==name]
                ratio=[x/times['1_1_0_1_4'][k] for k,x in v.items()]
                q=statistics.quantiles(v.values(),n=4)
                out.writerow((seed,name,len(v),*(round(val,4) for val in (q[1],q[0],q[2],statistics.median(ratio))),
                              sum(z>1 for z in ratio),max(float(r['relerr']) for r in records),
                              max(float(r['sample']) for r in records),statistics.median(float(r['setup_ms']) for r in records)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description="Benchmark the 65,536-point FFT.")
    parser.add_argument('mode',nargs='?',choices=['holdout','screen'],default='holdout')
    parser.add_argument('--out',type=Path,help='Write CSVs here (default: a fresh temporary directory).')
    args=parser.parse_args()
    folder=args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix='fft65536-'))
    folder.mkdir(parents=True,exist_ok=True)
    names=('screen','mixed') if args.mode=='screen' else ('holdout','results')
    for name in names:
        target=folder/(name+'.csv')
        if target.exists():
            parser.error(f'{target} already exists. Choose a fresh --out directory.')
    print(f'Writing results to {folder}',flush=True)
    if args.mode=='screen':
        trial(folder,itertools.product(range(3),repeat=3),'screen')
        mixed(folder)
    else:
        holdout(folder)
        report(folder)
