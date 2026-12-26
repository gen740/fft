#!/usr/bin/env python3
import argparse,csv,os,subprocess,sys
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from benchmark import locate
p=argparse.ArgumentParser()
p.add_argument("output",type=Path)
p.add_argument("--seeds",type=int,nargs="+",default=[913111,913123,913127])
p.add_argument("--rounds",type=int,default=21)
p.add_argument("--ms",type=float,default=5)
p.add_argument("--explore-layout",action="store_true")
a=p.parse_args()
here=Path(__file__).resolve().parent
inc=locate("FFTW_INCLUDE","*-fftw-double-3.3.11-dev/include/fftw3.h")
lib=locate("FFTW_LIBRARY","*-fftw-double-3.3.11/lib/libfftw3.dylib")
a.output.mkdir(parents=True,exist_ok=True)
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/"bench"
    subprocess.run(["clang++","-std=c++20","-O3","-mcpu=native","-ffp-contract=off","-Wno-deprecated-declarations",*(["-DEXPLORE_LAYOUT"] if a.explore_layout else []),"-I"+inc,"-L"+lib,str(here/"bench.cpp"),"-lfftw3","-framework","Accelerate","-o",str(exe)],check=True)
    with (a.output/"rows.csv").open("w") as f:
        f.write("seed,round,slot,method,loops,ns,error\n")
        for seed in a.seeds:
            f.write(subprocess.check_output([exe,str(seed),str(a.rounds),str(a.ms)],text=True,env=dict(os.environ,VECLIB_MAXIMUM_THREADS="1")))
d={}
for r in csv.DictReader((a.output/"rows.csv").open()):
    d.setdefault(r["method"],{})[(r["seed"],r["round"])]=(float(r["ns"]),float(r["error"]))
b=d["fftw"]
with (a.output/"summary.csv").open("w") as f:
    print("method,median_ns,paired_speed_vs_fftw,wins,runs,max_error",file=f)
    for k,z in sorted(d.items(),key=lambda x:median(y[0] for y in x[1].values())):
        print(k,round(median(y[0] for y in z.values()),3),round(median(b[j][0]/v[0] for j,v in z.items()),5),sum(v[0]<b[j][0] for j,v in z.items()),len(z),max(v[1] for v in z.values()),sep=",",file=f)
print((a.output/"summary.csv").read_text())
