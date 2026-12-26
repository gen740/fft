"""Time both public APIs against the corresponding FFTW PATIENT plans."""
from pathlib import Path
import argparse, csv, os, statistics, subprocess, sys, tempfile
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from diamond_cpu import locate

def summarize(folder):
    with (folder/'rows.csv').open() as src:
        data = list(csv.DictReader(src))
    with (folder/'summary.csv').open('x') as out:
        print('n,layout,reference,rounds,median_us,reference_us,paired_speedup,wins,max_rel_l2_both_layouts',file=out)
        for n in (1024, 65536):
            rows = [r for r in data if int(r['n']) == n]
            def times(name):
                return {(r['seed'], r['round']):float(r['ns'])/1000 for r in rows if r['method']==name}
            for layout, ref in [('split','fftw_split'), ('interleaved','fftw_interleaved'),
                                ('interleaved','fft_convert')]:
                a,b = times('fft_'+layout),times(ref)
                if not a or a.keys()!=b.keys(): raise ValueError("unpaired samples")
                ratios=[b[k]/a[k] for k in a]
                def median(xs):return round(statistics.median(xs),5)
                print(n,layout,ref,len(a),median(a.values()),median(b.values()),median(ratios),
                      sum(v>1 for v in ratios),max(float(r['max_rel_l2_both_layouts']) for r in rows),
                      sep=',',file=out)
    print((folder/'summary.csv').read_text())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='New directory for FFTW benchmark. Omit for validation only.')
    a=p.parse_args()
    cmd=[os.getenv('CXX','clang++'),'-std=c++20','-O3','-mcpu=native','-ffp-contract=off',here/'layouts.cpp']
    if a.out:
        inc=locate('FFTW_INCLUDE','*-fftw-double-3.3.11-dev/include/fftw3.h')
        lib=locate('FFTW_LIBRARY','*-fftw-double-3.3.11/lib/libfftw3.dylib')
        cmd+=['-DWITH_FFTW','-I'+inc,'-L'+lib,'-lfftw3']
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'compare'
        subprocess.run(cmd+['-o',exe],check=True)
        if not a.out:
            subprocess.run([exe],check=True)
            return
        a.out.mkdir(parents=True,exist_ok=False)
        with (a.out/'rows.csv').open('x') as out, (a.out/'build.txt').open('x') as log:
            print(subprocess.check_output([cmd[0],'--version'],text=True).splitlines()[0],file=log,flush=True)
            print(' '.join(cmd[1:5]),file=log,flush=True)
            print('n,seed,round,slot,method,loops,ns,max_rel_l2_both_layouts',file=out,flush=True)
            for seed in (823117,823127,823129):
                subprocess.run([exe,str(seed),'17'],check=True,stdout=out,stderr=log)
    summarize(a.out)
if __name__=='__main__': main()
