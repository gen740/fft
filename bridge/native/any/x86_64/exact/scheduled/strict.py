"""Build both fixed SIMD schedules, check all arithmetic lanes, then benchmark.

The assembly analyzed here is the input used to produce the linked object.
Run this file from the scheduled directory on a single pinned logical CPU.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
import tempfile

from run import HERE, BRIDGE, GATE_HASH, gates, summarize
from audit import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True, help='new output directory')
    parser.add_argument('--assembly', type=Path, help='optionally save the AT&T source here')
    parser.add_argument('--seed', type=int, default=11522391)
    parser.add_argument('--runs', type=int, default=3)
    a = parser.parse_args()
    if not __debug__ or platform.system()!='Linux' or platform.machine()!='x86_64':
        parser.error('requires x86-64 Linux with AVX2, FMA3 and Python assertions')
    if len(os.sched_getaffinity(0))!=1:
        parser.error('pin one logical CPU with taskset -c')
    seeds = [a.seed+10000*i for i in range(a.runs)]
    if not seeds or any(not 0<=s<=2**32-195 or {23881,9043793}.intersection((s,s+97,s+194)) for s in seeds):
        parser.error('invalid evaluation seeds')
    root = a.out.resolve()
    root.mkdir(parents=True)
    if a.assembly:
        a.assembly = a.assembly.resolve()
    raw = gates(HERE.parent/'gates.txt.gz')
    cxx = os.environ.get('CXX','clang++')
    flags = ['-std=c++23','-O3','-march=native','-ffp-contract=off','-fno-slp-vectorize','-I../..']
    link = ['-lfftw3']
    if inc:=os.environ.get('FFTW_INCLUDE'):
        flags += ['-I'+inc]
    if lib:=os.environ.get('FFTW_LIBRARY'):
        link = ['-L'+lib,'-Wl,-rpath,'+lib,*link]
    cpu = next(line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines()
               if line.startswith('model name'))
    info = dict(compiler=subprocess.check_output([cxx,'--version'],text=True),
                flags=flags,link=link,cpu=cpu,cpu_affinity=sorted(os.sched_getaffinity(0)),
                platform=platform.platform(),oracle_sha256=GATE_HASH,
                check_only=False,rounds=9,seeds=3,ms=3)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        asm,obj,exe,dep = (tmp/f for f in ('kernels.s','bench.o','bench','bench.d'))
        def run(*cmd, **kwargs):
            subprocess.run(cmd, check=True, cwd=HERE, **kwargs)
        run(cxx,*flags,'-MMD','-MF',dep,'-MT','obj','-S','bench.cpp','-o',asm)
        if a.assembly:
            with a.assembly.open('xb') as f:
                f.write(asm.read_bytes())
        with (root/'registers.csv').open('x') as f:
            run(sys.executable,'-B','registers.py',asm,'--strict',stdout=f)
        run(cxx,'-c',asm,'-o',obj)
        with (root/'metrics.csv').open('x') as f:
            run(sys.executable,'-B','metrics.py',asm,'--object',obj,stdout=f)
        run(cxx,obj,*link,'-o',exe)
        src = {HERE/name for name in ('strict.py','metrics.py','registers.py','run.py','audit.py','../verify.py')}
        names = dep.read_text().replace('\\\n',' ').split(':',1)[1]
        for name in shlex.split(names):
            path = (HERE/name.replace('$$','$')).resolve()
            if path.is_relative_to(BRIDGE):
                src.add(path)
        info['source_sha256'] = {os.path.relpath(f,HERE):hashlib.sha256(f.read_bytes()).hexdigest()
                                 for f in sorted(src)}
        info['assembly_sha256'] = hashlib.sha256(asm.read_bytes()).hexdigest()
        info['binary_sha256'] = hashlib.sha256(exe.read_bytes()).hexdigest()
        checks = subprocess.check_output([exe,'check'],input=raw).decode('ascii')
        print(checks,end='',flush=True)
        for i,seed in enumerate(seeds,1):
            out = root/('run'+str(i))
            out.mkdir()
            (out/'build.json').write_text(json.dumps(dict(info,first_seed=seed),indent=2)+'\n')
            (out/'checks.csv').write_text('layout,bases,random,gates,offset_pairs,max_basis_abs\n'+checks)
            (out/'rows.csv').write_text('layout,seed,round,slot,method,loops,ns,rel_l2,fftw_vs_direct,cpu,end_cpu\n')
            (out/'plans.csv').write_text('layout,method,plan,setup_ms\n')
            for packed in ('0','1'):
                run(exe,packed,str(seed),out)
            summarize(out)
            audit(out)
            sys.stdout.flush()


if __name__=='__main__':
    main()
