"""Replay *both* exact circuits, without codegen. Time arithmetic plus interpretation."""
from pathlib import Path
import struct, subprocess, tempfile, statistics, csv
from bench_native import program, source, compile_replay, replay_options

def binary(m,old,path,circuits):
    out,ops=source(m,'tree') if old else program(m,circuits)
    n=1<<m
    ids=[0]*(2*n)
    for k,i in out.items():ids[2*(i%n)+i//n]=k
    assert all(ids)
    with path.open('wb') as f:
        f.write(struct.pack('=II',n,len(ops)))
        for a,b,c in ops:
            f.write(struct.pack('=iid',a,abs(b),c if b>0 else -c))
        f.write(struct.pack(f'={2*n}I',*ids))

def run(folder, sizes, circuits):
    with tempfile.TemporaryDirectory() as td,(folder/'accuracy.csv').open('x') as a,(folder/'replay_rows.csv').open('x') as t:
        a.write('n,signal,method,rel2_vs_vdsp,bins,peak_direct_over_total_l2,rel2_vs_direct_or_minus1\n')
        t.write('n,round,method,slot,loops,ns\n')
        tmp=Path(td)
        exe=tmp/'replay'
        compile_replay(exe)
        for n in sizes:
            m = n.bit_length()-1
            paths=[tmp/'old',tmp/'new']
            for old,path in zip((True,False),paths):binary(m,old,path,circuits)
            for line in subprocess.check_output([exe,*paths],text=True).splitlines():
                tag,row=line.split(',',1)
                print(row,file=a if tag=='accuracy' else t,flush=True)
    with (folder/'replay_rows.csv').open() as f:rows=list(csv.DictReader(f))
    with (folder/'replay.csv').open('x') as f:
        print('n,method,median_ns,rounds',file=f)
        for n in sizes:
            for method in ('tree','bridge'):
                values=[float(r['ns']) for r in rows if r['method']==method and int(r['n'])==n]
                print(n,method,statistics.median(values),len(values),file=f,sep=',')

if __name__=='__main__':
    args = replay_options(__doc__, ('accuracy.csv', 'replay_rows.csv', 'replay.csv'))
    run(args.out, args.sizes, args.circuits)
