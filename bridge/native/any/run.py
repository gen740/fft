#!/usr/bin/env python3
"""Benchmark fixed positive-exponent FFT plans on Apple Silicon or x86-64 Linux. Default to code 0, with tuned kernels at 1024 and 65536 under --avx."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import shlex
from statistics import median
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
LENGTHS = [32, 64, 125, 128, 256, 257, 323, 509, 512, 1000, 1009, 1024, 1536,
           2048, 4096, 8192, 16384, 32768, 65536]
MODES = ('estimate','measure','patient','exhaustive')
REPLAY = ('selected','dedicated','diamond')
HEADERS = {
    'rows': 'n,layout,seed,round,slot,method,loops,ns,rel_l2_vs_fftw,fftw_vs_direct',
    'plans': 'n,layout,method,available,tried,code,plan,search_ms,setup_ms',
    # Archive readers expect a history header even for fixed plans.
    'history': 'n,layout,method,step,rule,code,option,implementation,loops,ns0,ns1,ns2,ns3,ns4,median_ns',
}


def fftw_path(env, leaf):
    if os.environ.get(env):
        return os.environ[env]
    if sys.platform=='linux':
        import shutil
        if shutil.which('pkg-config'):
            kind='includedir' if env=='FFTW_INCLUDE' else 'libdir'
            path=subprocess.run(['pkg-config','--variable='+kind,'fftw3'],capture_output=True,text=True)
            if path.returncode==0 and (Path(path.stdout.strip())/Path(leaf).name).exists():
                return path.stdout.strip()
        if env=='FFTW_LIBRARY':
            for where in ('/usr/lib/x86_64-linux-gnu','/usr/lib64','/usr/lib'):
                if (Path(where)/'libfftw3.so').exists():
                    return where
    for root in [Path('/opt/homebrew/opt/fftw'), Path('/usr/local'), Path('/usr')]:
        if (root/leaf).exists():
            return str((root/leaf).parent)
    candidates = sorted(Path('/nix/store').glob('*-fftw-double-3.3.11*/'+leaf))
    if candidates:
        return str(candidates[0].parent)
    raise SystemExit('Set '+env+' to the directory containing '+Path(leaf).name)


def build(args, folder):
    mode='check' if args.check else 'replay' if args.replay else 'direct'
    print('Mode:',mode,flush=True)
    inc = fftw_path('FFTW_INCLUDE', 'include/fftw3.h')
    linux = sys.platform=='linux' and platform.machine()=='x86_64'
    lib = fftw_path('FFTW_LIBRARY', 'lib/libfftw3.so' if linux else 'lib/libfftw3.dylib')
    compiler = os.getenv('CXX', 'clang++')
    flags = ['-std=c++23', '-O3', '-mcpu=native', '-ffp-contract=off', '-Wno-deprecated-declarations']
    link = ['-L'+lib, '-lfftw3', '-framework', 'Accelerate']
    if linux:
        flags[2]='-march=native'
        flags += ['-I'+str(HERE/'x86_64')]
        link=['-L'+lib, '-Wl,-rpath,'+lib, '-lfftw3']
    if args.exact:
        flags += ['-DABFFT_EXACT']
    if args.sanitize:
        flags += ['-O1', '-g', '-fsanitize=address,undefined', '-fno-omit-frame-pointer']
    exe = folder/'run'
    units = ['generic', 'smooth', 'power', 'plan', 'check' if args.check else 'bench']

    if args.avx:
        if not linux:
            raise SystemExit('--avx requires Linux x86-64 with AVX2 and FMA')
        units.append('x86_64/avx1024')
        flags += ['-DABFFT_AVX']
    if args.initial:
        flags += ['-DABFFT_NO_ODD']
    else:
        units.append('odd_dev/odd')

    def compile_unit(unit):
        obj = folder/(Path(unit).name+'.o')
        subprocess.run([compiler, *flags, '-I'+inc, '-MMD', '-MF', obj.with_suffix('.d'),
                        '-MT', 'unit', '-c', HERE/(unit+'.cpp'), '-o', obj], check=True)
        return obj

    with ThreadPoolExecutor(max_workers=4) as pool:
        objects = list(pool.map(compile_unit, units))
    subprocess.run([compiler, *flags, *objects, *link, '-o', exe], check=True)

    def output(*cmd):
        return subprocess.check_output(cmd, text=True).strip()

    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    # Get transitive dependencies from the compiler, including parent headers.
    # Include the driver and independent audit alongside the native sources.
    sources={HERE/'run.py',HERE/'audit.py'}
    for obj in objects:
        deps=obj.with_suffix('.d').read_text().replace('\\\n',' ')
        for item in shlex.split(deps.split(':',1)[1]):
            dep=Path(item.replace('$$','$')).resolve()
            if dep.is_relative_to(HERE.parent):
                sources.add(dep)
    cpu=os.environ.get('FFT_CPU')
    if not cpu:
        if linux:
            cpu=next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.startswith('model name'))
        else:
            cpu=subprocess.run(['sysctl','-n','machdep.cpu.brand_string'],capture_output=True,text=True).stdout.strip() or platform.machine()
    info = dict(mode=mode,compiler=output(compiler, '--version'), flags=flags, link=link,
                platform=platform.platform(), cpu=cpu,
                fftw_include=inc, command=sys.argv[1:], VECLIB_MAXIMUM_THREADS=1,
                source_sha256={os.path.relpath(p,HERE):sha(p) for p in sorted(sources)})
    if linux:
        info['cpu_affinity']=sorted(os.sched_getaffinity(0))
    return exe, info


def summarize(out):
    info = json.loads((out/'build.json').read_text())
    all_modes = info['planner']=='all'
    modes = {'fftw_'+mode:mode for mode in MODES} if all_modes else {'fftw':info['planner']}
    with (out/'plans.csv').open() as src:
        setup = {(int(r['n']),r['layout'],r['method']):r['setup_ms'] for r in csv.DictReader(src)}
    data = {}
    errors = {}
    with (out/'rows.csv').open() as src:
        for r in csv.DictReader(src):
            case = int(r['n']), r['layout']
            m = r['method']
            key = r['seed'], r['round']
            dest = data.setdefault(case, {}).setdefault(m, {})
            if key in dest:
                raise ValueError('duplicate sample')
            dest[key] = float(r['ns']) / 1000
            errors[case,m] = max(errors.get((case,m),0),float(r['rel_l2_vs_fftw']))
    with (out/'summary.csv').open('x') as stream, (out/'modes.csv').open('x') as comparison:
        compact=csv.writer(comparison,lineterminator='\n')
        columns=[m+'_'+suffix for m in modes.values() for suffix in ('us','setup_ms')]
        compact.writerow(['n','layout','method','median_us',*columns,'fastest_fftw','fftw_over_method',
                          'fftw_wins','rounds','fastest_external','external_over_method'])
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow('n layout method median_us rounds fastest_external external_us external_over_method wins max_rel_l2_vs_fftw diamond_over_method ordered_over_method previous_over_method pre_crt_over_method fastest_fftw fftw_us fftw_over_method fftw_wins'.split())
        print('       N layout    selected/us diamond/us FFTW/us FFTW/selected FFTW mode  ext/selected  fastest external')
        for (n,layout), methods in data.items():
            def med(name):
                return median(methods[name].values()) if name in methods else math.nan
            if not modes.keys() <= methods.keys():
                raise ValueError('missing FFTW mode')
            fftw = min(modes, key=med)
            ext = min([name for name in (*modes,'vdsp_fft','vdsp_dft') if name in methods], key=med)
            new = 'selected'
            for name,a in methods.items():
                def ratio(other):
                    if other not in methods:
                        return ''
                    b = methods[other]
                    if b.keys() != a.keys():
                        raise ValueError('unpaired samples')
                    return round(median(b[k]/a[k] for k in a),7)
                writer.writerow([n,layout,name,round(med(name),8),len(a),ext,round(med(ext),8),ratio(ext),
                                 sum(a[k]<methods[ext][k] for k in a),errors[(n,layout),name],
                                 ratio('diamond'),ratio('dedicated'),ratio('previous'),ratio('pre_crt'),
                                 modes[fftw],round(med(fftw),8),ratio(fftw),sum(a[k]<methods[fftw][k] for k in a)])
                if name == new:
                    details=[x for m in modes for x in (round(med(m),8),setup[n,layout,m])]
                    compact.writerow([n,layout,name,round(med(name),8),*details,modes[fftw],ratio(fftw),
                                      sum(a[k]<methods[fftw][k] for k in a),len(a),ext,ratio(ext)])
                    print(f"{n:8} {layout:11} {med(name):9.4f} {med('diamond'):9.4f} {med(fftw):8.4f}"
                          f" {ratio(fftw):10.3f}    {modes[fftw]:10} {ratio(ext):10.3f}    {ext}",flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('lengths', nargs='*', type=int, help='positive integer lengths, default 257 1000 1024')
    p.add_argument('--replay',type=Path,metavar='PLANS_CSV',
                   help='use the archived selected, dedicated and diamond triplet for each requested case')
    p.add_argument('--avx',action='store_true',help='add four-lane AVX2/FMA plans on x86-64 Linux')
    p.add_argument('--control',type=Path,metavar='PLANS_CSV',
                   help='also time the selected plan from a two-lane archive')
    p.add_argument('--exact',action='store_true',help='include the full circuit at N=1024')
    p.add_argument('--initial',action='store_true',help='frozen menu before the odd coprime follow-up')
    p.add_argument('--seed',type=int,default=536311,help='first test seed, 23881 is reserved for calibration')
    p.add_argument('--suite', action='store_true', help='paper lengths')
    p.add_argument('--layout', choices=('split', 'interleaved', 'both'), default='both')
    p.add_argument('--planner', choices=(*MODES,'all'),default='measure',
                   help='all compares all four independently planned FFTW modes (potentially slow)')
    p.add_argument('--seeds',type=int,default=3)
    p.add_argument('--rounds',type=int,default=9)
    p.add_argument('--ms',type=float,default=3,help='target time per sample')
    p.add_argument('--check',action='store_true',help='check every plan and layout without benchmarking')
    p.add_argument('--sanitize',action='store_true',help='ASan and UBSan, with --check')
    p.add_argument('--out',type=Path,help='new results directory, default a fresh temporary directory')
    a=p.parse_args()
    lengths=list(dict.fromkeys((LENGTHS if a.suite else [])+a.lengths)) or [257,1000,1024]
    if min(lengths)<1 or max(lengths)>2**30-1 or not 1<=a.rounds<2**31 or not 1<=a.seeds<2**31 or not 0<a.ms<=10000:
        p.error('length, rounds, seeds and milliseconds must be positive and within bounds')
    if not 0<=a.seed<=2**32-1-97*(a.seeds-1) or 23881 in range(a.seed,a.seed+97*a.seeds,97):
        p.error('test seeds must fit uint32 and exclude calibration seed 23881')
    if a.replay and a.check:
        p.error('--replay is for timing only')
    if a.exact and (a.check or 1024 not in lengths):
        p.error('--exact requires a timing run that includes length 1024')
    cases = [(n,packed,layout) for n in lengths
             for packed,layout in enumerate(('split','interleaved')) if a.layout in ('both',layout)]
    def load_plans(path, methods):
        try:
            raw=path.read_bytes()
            records={}
            reader=csv.DictReader(io.StringIO(raw.decode()))
            if not {'n','layout','method','code','plan'}<=set(reader.fieldnames or ()):
                p.error(f'{path} needs a plans.csv header')
            for r in reader:
                if r['method'] not in methods:
                    continue
                key=int(r['n']),r['layout'],r['method']
                code=r['code']
                if (key in records or not code or not code.isascii() or not code.isdigit()
                        or int(code)>=2**32 or not r['plan']):
                    p.error(f'{path} has a duplicate or invalid menu plan at line {reader.line_num}')
                records[key]=code,r['plan']
        except (OSError,ValueError,TypeError,csv.Error) as exc:
            p.error(f'cannot read {path} as a plan archive ({exc})')
        for n,_,layout in cases:
            for method in methods:
                if (n,layout,method) not in records:
                    p.error(f'{path} missing {method} plan for {n} {layout}')
        return raw,records

    if a.replay:
        archive,selected=load_plans(a.replay,REPLAY)
    if a.control:
        if a.check:
            p.error('--control is for timing only')
        control,controls=load_plans(a.control,('selected',))
    if a.sanitize and not a.check:
        p.error('--sanitize requires --check')
    if a.out and a.out.exists():
        p.error('--out must be a new directory')
    with tempfile.TemporaryDirectory() as tmp:
        exe,meta=build(a,Path(tmp))
        if a.out:
            out=a.out.resolve()
            out.mkdir(parents=True)
        else:
            out=Path(tempfile.mkdtemp(prefix='fft-results-'))
        print(out,flush=True)
        meta.update(lengths=lengths,first_seed=a.seed,initial=a.initial,planner=a.planner,seeds=a.seeds,rounds=a.rounds,ms=a.ms,layout=a.layout)
        if a.replay:
            meta.update(replay_sha256=hashlib.sha256(archive).hexdigest())
            (out/'replayed.csv').write_bytes(archive)
        if a.control:
            meta.update(control_sha256=hashlib.sha256(control).hexdigest())
            (out/'control.csv').write_bytes(control)
        (out/'build.json').write_text(json.dumps(meta,indent=2)+'\n')
        env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1',FFT_SEED=str(a.seed))
        env.pop('ABFFT_CONTROL_CODE',None)
        env.pop('ABFFT_CONTROL_LABEL',None)
        if a.check:
            result=subprocess.check_output([exe,*map(str,lengths)],env=env,text=True)
            (out/'checks.txt').write_text(result)
            print(result,end='')
            return
        for stem,header in HEADERS.items():
            (out/(stem+'.csv')).write_text(header+'\n')
        if sys.platform=='linux':
            (out/'cpu.csv').write_text('n,layout,phase,cpu,unix_time\n')
        with (out/'versions.txt').open('x') as log:
            for n,packed,layout in cases:
                print(f'{n} {layout} {a.planner}',file=sys.stderr,flush=True)
                args=[exe,str(n),str(packed),a.planner,str(a.rounds),str(a.ms),str(a.seeds),out]
                if a.replay:
                    for method in REPLAY:
                        args.extend(selected[n,layout,method])
                if a.control:
                    env['ABFFT_CONTROL_CODE'],env['ABFFT_CONTROL_LABEL']=controls[n,layout,'selected']
                subprocess.run(args,env=env,check=True,stderr=log)
        summarize(out)

if __name__=='__main__':
    main()
