"""Verify the public C++ header and run the paired throughput comparison."""
import argparse
import csv
import io
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
from collections import defaultdict

from generate import generate
from bench_native import program, locate

HERE = Path(__file__).resolve().parent
CXX = [os.getenv('CXX','clang++'), '-std=c++20', '-O3', '-mcpu=native',
       '-ffp-contract=off', '-Wall', '-Wextra']
CASES = {
    'pair': {},
    'first': {'layout':'first'},
    'last': {'layout':'last'},
    'future': {'layout':'future'},
    'leaf32': {'leaf':32},
    'width2': {'width':2},
    'width4': {'width':4},
    'no_recycle': {'recycle':False},
    'one_base': {'gather':False},
    'immediate': {'packed':False},
}


def verify(folder):
    assert (HERE/'pair.hpp').read_text() == '\n'.join(generate())+'\n'
    exe=folder/'check'
    subprocess.run([*CXX,HERE/'verify.cpp','-o',exe],check=True)
    output,ops=program(10)
    text=''.join(f'{a} {b} {c.hex()}\n' for a,b,c in ops)
    text+=' '.join(str(w) for w in sorted(output,key=output.get))
    subprocess.run([exe],input=text,text=True,check=True)


def build(folder,screen):
    source=['#include "pair.hpp"',
            'struct Variant {const char* name;void (*code)(const double*,double*);};']
    entries=[]
    for name,opts in CASES.items():
        if name!='pair':
            if not screen:
                continue
            txt='\n'.join(generate(**opts)).replace('Pair1024',name)
            source.append(txt)
        label='Pair1024' if name=='pair' else name
        entries.append(f'{{"{name}",abfft::{label}::transform}}')
    source.append('Variant variants[]={'+','.join(entries)+'};')
    (folder/'variants.hpp').write_text('\n'.join(source)+'\n')
    inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
    lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
    exe=folder/'bench'
    subprocess.run([*CXX,'-Wno-deprecated-declarations',f'-I{folder}',f'-I{HERE}',
                    f'-I{inc}',f'-L{lib}',HERE/'benchmark.cpp','-lfftw3',
                    '-framework','Accelerate','-o',exe],check=True)
    return exe


def bench(folder,screen,seeds,rounds,ms,save):
    exe=build(folder,screen)
    data='seed,round,slot,method,loops,ns,error,setup_ms\n'
    for seed in seeds:
        data+=subprocess.check_output([exe,str(seed),str(rounds),str(ms)],text=True,
            env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1'))
    if save:
        save.write_text(data)
    items=defaultdict(dict)
    errors=defaultdict(list)
    for r in csv.DictReader(io.StringIO(data)):
        items[r['method']][r['seed'],r['round']]=float(r['ns'])
        errors[r['method']].append(float(r['error']))
    print('method,rounds,q1_ns,median_ns,q3_ns,median_ratio_to_pair,pair_wins,max_error')
    for name in sorted(items):
        row=items[name]
        q1,med,q3=statistics.quantiles(row.values(),method='inclusive')
        ratios=[x/items['pair'][k] for k,x in row.items()]
        print(f'{name},{len(row)},{q1:.2f},{med:.2f},{q3:.2f},'
              f'{statistics.median(ratios):.4f},{sum(v>1 for v in ratios)},'
              f'{max(errors[name]):.3g}')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen',action='store_true')
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument('--seeds',type=int,nargs='+')
    parser.add_argument('--rounds',type=int)
    parser.add_argument('--ms',type=float)
    parser.add_argument('--save',type=Path)
    a=parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        folder=Path(d)
        verify(folder)
        if not a.check_only:
            bench(folder,a.screen,a.seeds or ([61703] if a.screen else [83537,83561,83563]),
                  a.rounds or (9 if a.screen else 17),a.ms or (2 if a.screen else 5),a.save)
