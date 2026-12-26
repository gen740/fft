"""Lower verified ABFMA to native code using the existing benchmark's sign policy."""
import csv, os, subprocess, gzip, tempfile, statistics, hashlib
from pathlib import Path
from run import ROOT
from diamond_cpu import locate, source, sign_program, emit_signed, scan, FIELDS, numerical
from collections import defaultdict

def program(m):
    n=1<<m
    content=gzip.decompress((ROOT/f'results/{n}.slp.gz').read_bytes())
    with (ROOT/'results/counts.csv').open() as f:
        row=next(v for v in csv.DictReader(f) if int(v['n'])==n)
    assert hashlib.sha256(content).hexdigest()==row['slp_sha256']
    operations=[]
    out={}
    constants=[1.]
    for line in content.decode().splitlines()[1:]:
        tag,*args=line.split()
        v=list(map(int,args))
        if tag=='C':constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
        elif tag=='D':constants.append(constants[v[0]]+constants[v[1]])
        elif tag=='F':operations.append((v[0],v[1],constants[v[2]]))
        elif tag=='Y':
            k=len(out)//2
            out[v[0]]=k
            out[v[1]]=k+n
        else:raise ValueError(tag)
    assert len(out)==2*n and len(operations)==int(row['flaps'])
    return out,operations
