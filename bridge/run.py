"""Reproduce the frozen hybrid, count its executed instructions and save witnesses."""
import argparse, csv, gzip, hashlib, io, json, shutil, sys
from pathlib import Path
from tempfile import TemporaryFile
from rules import ROOT, route, orientation, Mirror, Generate, kind
from diamond_emit import count
from collections import Counter
import check

def formula(m):
    if m<4:return [0,4,16,47][m]
    top=(336*m-233)*(1<<m)+360+152*(-1)**m
    assert top%144==0
    return top//144

def circuit(m,output,proof=True):
    early,straight=route(m)
    n=Mirror(m,proof,mode=straight,early=early)
    p=Generate(n,orientation,output,proof)
    p.build()
    hist=Counter(kind(n,d) for d in n.links)
    assert all(p.live) and p.unity+p.fma==formula(m)
    return hist,p.unity,p.fma

def executable(stream):
    for line in stream:
        if line.startswith('ABFMA 3 '):
            yield line
            break
    else:raise ValueError('missing circuit')
    for line in stream:
        if not line.startswith('P '):yield line

def audit(m,folder,save):
    n=1<<m
    with TemporaryFile('w+t',encoding='ascii') as f:
        hist,a,b=circuit(m,f)
        f.seek(0)
        checked=check.check(f)
        assert (a,b,a+b)==checked[5:8]
        f.seek(0)
        if save:
            with (folder/f'{n}.proof.gz').open('wb') as raw:
                with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=3) as z:
                    shutil.copyfileobj(f.buffer,z,1<<20)
            f.seek(0)
        sha=hashlib.sha256()
        def write(out):
            for line in executable(f):
                data=line.encode('ascii')
                sha.update(data)
                if out:out.write(data)
        if save:
            with (folder/f'{n}.slp.gz').open('wb') as raw:
                with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=3) as z:
                    write(z)
        else:write(None)
    old=count(m,True,False,True)
    return (*checked,0,a+2*b,old,old-a-b,sum(hist.values()),' '.join(f'{k}={v}' for k,v in sorted(hist.items())),sha.hexdigest())

if __name__=='__main__':
    if not __debug__:raise SystemExit("use assertions")
    p=argparse.ArgumentParser()
    p.add_argument('powers',nargs='*',type=int)
    p.add_argument('--out',type=Path,default=ROOT/'results')
    p.add_argument('--slp',action='store_true')
    p.add_argument('--proof',action='store_true')
    args=p.parse_args()
    if args.slp or args.proof:
        assert len(args.powers)==1 and args.slp!=args.proof
        circuit(args.powers[0],sys.stdout,args.proof)
    else:
        args.out.mkdir(exist_ok=True,parents=True)
        out=csv.writer(sys.stdout,lineterminator='\n')
        out.writerow('n,blocks,reference,claims,constants,add,fma,flaps,depth,mul,flops,previous,saved,links,types,slp_sha256'.split(','))
        for m in args.powers or range(1,17):
            out.writerow(audit(m,args.out,m in (5,10,16)))
            sys.stdout.flush()
