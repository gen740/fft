"""Check the small-angle guard against the minimum-count circuit."""
from run import route, Mirror, Generate, orientation, kind, check, formula, executable
from pathlib import Path
from bench_native import checked_slp, compile_replay, replay_options
from program import numerical
from tempfile import TemporaryDirectory, TemporaryFile
import struct, subprocess

def variant(m,out):
    early,straight=route(m)
    graph=Mirror(m,True,mode=straight,early=early)
    p=Generate(graph,orientation,out,True)
    assert all(p.live)
    worst=1.
    for idx,d in enumerate(graph.links):
        if kind(graph,d)!='HHRR':continue
        t=graph.cells[d.u].c
        (a,j),=tuple((a,j) for a,j in t[1] if j>0)
        k=(1<<(j-2))-a
        assert k>0 and k%2==1 and 8*k<1<<j
        if k*j*j<1<<j:p.live[idx]=0
        else:worst=max(worst,1/numerical(t))
    p.build()
    return len(p.live)-sum(p.live),worst

def binary(f,path,n,total):
    constants=[1.]
    ops=0
    out=[]
    with path.open('wb') as g:
        g.write(struct.pack('=II',n,total))
        assert next(f).split()==['ABFMA','3',str(n),'complex']
        for line in f:
            tag,*args=line.split()
            v=list(map(int,args))
            if tag=='C':constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
            elif tag=='D':constants.append(constants[v[0]]+constants[v[1]])
            elif tag=='F':
                a,b,c=v
                g.write(struct.pack('=iid',a,abs(b),constants[c] if b>0 else -constants[c]))
                ops+=1
            else:
                assert tag=='Y'
                out.extend(v)
        assert ops==total and len(out)==2*n
        g.write(struct.pack(f'={2*n}I',*out))

def evaluate(folder, sizes, circuits):
    with TemporaryDirectory() as td,(folder/'guarded.csv').open('x') as stats,(folder/'guarded_error.csv').open('x') as data:
        tmp=Path(td)
        exe=tmp/'replay'
        compile_replay(exe)
        print('n,extra,max_recip,flaps,add,fma,flops,depth',file=stats)
        print('n,signal,method,rel2_vs_vdsp,bins,peak_direct_over_total_l2,rel2_vs_direct_or_minus1',file=data)
        for n in sizes:
            m=n.bit_length()-1
            with TemporaryFile('w+t',encoding='ascii') as f:
                extra,worst=variant(m,f)
                f.seek(0)
                row=check.check(f)
                assert row[-2]==formula(m)+extra
                print(n,extra,worst,row[-2],row[5],row[6],row[-2]+row[6],row[-1],sep=',',file=stats,flush=True)
                f.seek(0)
                binary(executable(f),tmp/'guard',n,row[-2])
            with checked_slp(m, circuits) as (f, count):
                binary(f,tmp/'min',n,count)
            for line in subprocess.check_output([exe,tmp/'guard',tmp/'min'],text=True).splitlines():
                if line.startswith('accuracy,'):
                    print(line.split(',',1)[1].replace(',tree,',',guarded,'),file=data,flush=True)

if __name__=='__main__':
    args = replay_options(__doc__, ('guarded.csv', 'guarded_error.csv'))
    evaluate(args.out, args.sizes, args.circuits)
