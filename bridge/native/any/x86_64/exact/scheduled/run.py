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
BRIDGE=HERE.parents[4]
GATE_HASH='1b848651de0afd493675f28606554c7293fd763b40cd5e97ff1ccaa58a06b6a2'
MODES=('estimate','measure','patient','exhaustive')


def gates(path):
    raw=path.read_bytes()
    if path.suffix=='.gz':
        raw=gzip.decompress(raw)
    if hashlib.sha256(raw).hexdigest()!=GATE_HASH:
        raise ValueError('Scalar oracle differs from the frozen binary64 coefficients. '
                         'Use --gates ../gates.txt.gz from the matching build.')
    return raw


def summarize(out):
    with (out/'rows.csv').open() as f:
        rows=list(csv.DictReader(f))
    with (out/'summary.csv').open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        methods=('avx','scheduled',*MODES)
        writer.writerow(['layout',*(m+'_us' for m in methods),'best_fftw','avx_over_scheduled',
                         'fftw_over_scheduled','wins_vs_avx','wins_vs_fftw','scheduled_rel_l2'])
        for layout in ('split','interleaved'):
            cases=[r for r in rows if r['layout']==layout]
            data={m:{(r['seed'],r['round']):float(r['ns']) for r in cases if r['method']==m}
                  for m in methods}
            times={m:median(data[m].values())/1000 for m in methods}
            best=min(MODES,key=times.get)
            def ratios(m):
                return [data[m][k]/t for k,t in data['scheduled'].items()]
            error=max(float(r['rel_l2']) for r in cases if r['method']=='scheduled')
            writer.writerow([layout,*times.values(),best,
                             *(median(ratios(m)) for m in ('avx',best)),
                             *(sum(x>1 for x in ratios(m)) for m in ('avx',best)),error])
    print((out/'summary.csv').read_text(),end='')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='new results directory')
    p.add_argument('--seed',type=int,default=9043847)
    p.add_argument('--check',action='store_true',help='check both exact kernels without timing')
    p.add_argument('--gates',type=Path,help='frozen scalar oracle, plain or gzip')
    a=p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    if a.out is None or a.out.exists():
        p.error('--out requires a new directory')
    if not 0<=a.seed<=2**32-195 or {23881,9043793}.intersection((a.seed,a.seed+97,a.seed+194)):
        p.error('invalid seed or conflict with calibration')
    if platform.system()!='Linux' or platform.machine()!='x86_64':
        p.error('requires x86-64 Linux with AVX2 and FMA3')
    if not a.check and len(os.sched_getaffinity(0))!=1:
        p.error('pin the benchmark to one available logical CPU with taskset -c')
    default=HERE.parent/'gates.txt.gz'
    raw=gates(a.gates or default)
    out=a.out.resolve()
    out.mkdir(parents=True)
    compiler=os.environ.get('CXX','clang++')
    flags=['-std=c++23','-O3','-march=native','-ffp-contract=off','-I../..']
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
        obj=exe.with_suffix('.o')
        dep=exe.with_suffix('.d')
        subprocess.run([compiler,*flags,'-MMD','-MF',dep,'-MT','obj','-c','bench.cpp','-o',obj],
                       check=True,cwd=HERE)
        names=dep.read_text().replace('\\\n',' ').split(':',1)[1]
        for name in shlex.split(names):
            path=(HERE/name.replace('$$','$')).resolve()
            if path.is_relative_to(BRIDGE):
                sources.add(path)
        subprocess.run([compiler,*flags,obj,*link,'-o',exe],cwd=HERE,check=True)
        info['source_sha256']={os.path.relpath(f,HERE):hashlib.sha256(f.read_bytes()).hexdigest()
                               for f in sorted(sources)}
        (out/'build.json').write_text(json.dumps(info,indent=2)+'\n')
        checks=subprocess.check_output([exe,'check'],input=raw).decode('ascii')
        (out/'checks.csv').write_text('layout,bases,random,gates,offset_pairs,max_basis_abs\n'+checks)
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
