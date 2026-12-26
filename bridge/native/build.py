"""Build inside a temporary directory. No downloads, installs or global compiler flags."""
from pathlib import Path
import os,sys,statistics,csv,subprocess,argparse,tempfile
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from diamond_cpu import locate
CXX=[os.getenv('CXX','clang++'),'-O3','-mcpu=native','-ffp-contract=off']
def build(tmp,model,raw=True):
    inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
    lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
    old=Path(os.environ.get('FFT_REPO',HERE.parents[1]))/'native'
    flags=['-std=c++20','-I'+str(model),'-I'+str(HERE),'-I'+inc,'-I'+str(old),'-Wno-deprecated-declarations']
    files=[HERE/'bench.cpp']
    if raw:
        sys.path.insert(0,str(HERE.parent))
        from bench_native import program,source,emit_signed,sign_program
        flags.append('-DRAW')
        for name,(out,ops) in [('tree',source(10,'tree')),('bridge',program(10))]:
            f=tmp/(name+'.cpp')
            with f.open('w') as stream:
                emit_signed(10,name,stream,out,ops,*sign_program(10,out,ops,None))
            # Only single-transform variants are called in this experiment.
            s=f.read_text()
            stop=s.index(f'void {name}2(')
            f.write_text(s[:s.rfind('extern "C"',0,stop)])
            files.append(f)
    subprocess.run([*CXX,*flags,*files,'-L'+lib,'-lfftw3','-framework','Accelerate','-o',tmp/'bench'],check=True)
def report(folder):
    d={}
    med=statistics.median
    for r in csv.DictReader((folder/'rows.csv').open()):
        d.setdefault(r['method'],{})[r['seed'],r['round']]=float(r['ns']),float(r['error']),float(r['setup_ns'])
    with (folder/'summary.csv').open('w') as f:
        print('method,median_ns,p25,p75,vs_fftw,wins_fftw,vs_old,wins_old,runs,max_rel_l2,setup_us',file=f)
        for k,x in sorted(d.items(),key=lambda p:med(v[0] for v in p[1].values())):
            def cmp(y):
                ratios=[d[y][i][0]/x[i][0] for i in x]
                return round(med(ratios),5),sum(v>1 for v in ratios)
            a,e,u=zip(*x.values())
            p=statistics.quantiles(a,n=4)
            print(k,round(med(a),3),round(p[0],3),round(p[2],3),*cmp('fftw'),*cmp('old'),len(a),max(e),round(med(u)/1000,3),sep=',',file=f)
    print((folder/'summary.csv').read_text())
def benchmark(tmp,folder,seeds,rounds,ms):
    with (folder/'rows.csv').open('w') as f:
        f.write('seed,round,slot,method,loops,ns,error,setup_ns\n')
        f.flush()
        for seed in seeds:
            subprocess.run([tmp/'bench',str(seed),str(rounds),str(ms)],check=True,
                           env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1'),stdout=f)
    report(folder)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    p.add_argument('--quick',action='store_true')
    a=p.parse_args()
    folder=a.output.resolve()
    folder.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        build(tmp,HERE,not a.quick)
        if a.quick:benchmark(tmp,folder,[61797],7,2)
        else:benchmark(tmp,folder,[819011,819013,819017],21,5)
