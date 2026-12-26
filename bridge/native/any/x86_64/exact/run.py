"""Build the two exact 1024-point kernels, check them and time single transforms."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
from statistics import median
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
BRIDGE=HERE.parents[3]
GATE_HASH='1b848651de0afd493675f28606554c7293fd763b40cd5e97ff1ccaa58a06b6a2'
MODES=('estimate','measure','patient','exhaustive')


def gates(path):
    if path is None:
        # Use the archived signed scalar program before any SIMD mapping.
        sys.path.insert(0,str(BRIDGE))
        from bench_native import program
        out,ops=program(10)
        text=''.join(f'{a} {b} {c.hex()}\n' for a,b,c in ops)
        text+=' '.join(str(w) for w in sorted(out,key=out.get))+'\n'
        raw=text.encode('ascii')
    else:
        raw=path.read_bytes()
        if path.suffix=='.gz':
            raw=gzip.decompress(raw)
    if hashlib.sha256(raw).hexdigest()!=GATE_HASH:
        raise ValueError('Scalar oracle differs from the frozen binary64 coefficients. '
                         'Use --gates gates.txt.gz from the matching build.')
    return raw


def summarize(out):
    with (out/'rows.csv').open() as f:
        rows=list(csv.DictReader(f))
    with (out/'summary.csv').open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        methods=('exact','avx','flat',*MODES)
        writer.writerow(['layout',*(m+'_us' for m in methods),'best_fftw','exact_over_avx',
                         'flat_over_avx','fftw_over_avx','wins_vs_exact','wins_vs_fftw','avx_rel_l2'])
        for layout in ('split','interleaved'):
            cases=[r for r in rows if r['layout']==layout]
            data={m:{(r['seed'],r['round']):float(r['ns']) for r in cases if r['method']==m}
                  for m in methods}
            times={m:median(data[m].values())/1000 for m in methods}
            best=min(MODES,key=times.get)
            def ratios(m):
                return [data[m][k]/t for k,t in data['avx'].items()]
            error=max(float(r['rel_l2']) for r in cases if r['method']=='avx')
            writer.writerow([layout,*times.values(),best,
                             *(median(ratios(m)) for m in ('exact','flat',best)),
                             *(sum(x>1 for x in ratios(m)) for m in ('exact',best)),error])
    print((out/'summary.csv').read_text(),end='')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='new results directory')
    p.add_argument('--seed',type=int,default=7281931)
    p.add_argument('--check',action='store_true',help='check both exact kernels without timing')
    p.add_argument('--gates',type=Path,help='frozen scalar oracle, plain or gzip')
    p.add_argument('--export',type=Path,help='convert the archived program to a text oracle and quit')
    a=p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    if a.export:
        raw=gates(None)
        with a.export.open('xb') as f:
            f.write(gzip.compress(raw,mtime=0) if a.export.suffix=='.gz' else raw)
        return
    if a.out is None or a.out.exists():
        p.error('--out requires a new directory')
    if not 0<=a.seed<=2**32-195 or 23881 in (a.seed,a.seed+97,a.seed+194):
        p.error('invalid seed or conflict with calibration')
    if platform.system()!='Linux' or platform.machine()!='x86_64':
        p.error('requires x86-64 Linux with AVX2 and FMA3')
    default=HERE/'gates.txt.gz'
    raw=gates(a.gates or (default if default.is_file() else None))
    out=a.out.resolve()
    out.mkdir(parents=True)
    compiler=os.environ.get('CXX','clang++')
    flags=['-std=c++23','-O3','-march=native','-ffp-contract=off','-I..']
    link=['-lfftw3']
    if inc:=os.environ.get('FFTW_INCLUDE'):
        flags+=['-I'+inc]
    if lib:=os.environ.get('FFTW_LIBRARY'):
        link=['-L'+lib,'-Wl,-rpath,'+lib,*link]
    cpu=next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines()
             if line.startswith('model name'))
    info=dict(compiler=subprocess.check_output([compiler,'--version'],text=True),
              flags=flags,link=link,cpu=cpu,cpu_affinity=sorted(os.sched_getaffinity(0)),
              platform=platform.platform(),first_seed=a.seed,oracle_sha256=GATE_HASH,
              check_only=a.check,rounds=9,seeds=3,ms=3)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bench'
        sources={HERE/'audit.py',HERE/'run.py'}
        objects=[]
        for unit in ('bench.cpp','../avx1024.cpp'):
            obj=Path(tmp)/(Path(unit).stem+'.o')
            dep=obj.with_suffix('.d')
            subprocess.run([compiler,*flags,'-MMD','-MF',dep,'-MT','obj','-c',unit,'-o',obj],
                           check=True,cwd=HERE)
            objects.append(obj)
            names=dep.read_text().replace('\\\n',' ').split(':',1)[1]
            for name in shlex.split(names):
                path=(HERE/name.replace('$$','$')).resolve()
                if path.is_relative_to(BRIDGE):
                    sources.add(path)
        subprocess.run([compiler,*flags,*objects,*link,'-o',exe],cwd=HERE,check=True)
        info['source_sha256']={os.path.relpath(f,HERE):hashlib.sha256(f.read_bytes()).hexdigest()
                               for f in sorted(sources)}
        (out/'build.json').write_text(json.dumps(info,indent=2)+'\n')
        checks=subprocess.check_output([exe,'check'],input=raw).decode('ascii')
        (out/'checks.csv').write_text('layout,bases,random,gates,max_basis_abs\n'+checks)
        print(checks,end='',flush=True)
        if not a.check:
            (out/'rows.csv').write_text('layout,seed,round,slot,method,loops,ns,rel_l2,fftw_vs_direct,cpu,end_cpu\n')
            (out/'plans.csv').write_text('layout,method,plan,setup_ms\n')
            for packed in ('0','1'):
                subprocess.run([exe,packed,str(a.seed),out],check=True)
            summarize(out)
    subprocess.run([sys.executable,'-B',HERE/'audit.py',out],check=True)


if __name__=='__main__':
    main()
