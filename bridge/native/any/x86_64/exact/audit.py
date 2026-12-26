"""Independently recompute the 1024-point exact-kernel timing tables."""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys

HERE=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('enable assertions')


def audit(out):
    def rows(name):
        with (out/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    info=json.loads((out/'build.json').read_text())
    assert info['oracle_sha256']=='1b848651de0afd493675f28606554c7293fd763b40cd5e97ff1ccaa58a06b6a2'
    assert info['rounds']==9 and info['seeds']==3 and info['ms']==3
    assert '-ffp-contract=off' in info['flags'] and '-lfftw3' in info['link']
    assert {'bench.cpp','exact_avx.hpp','../../../exact.hpp','../avx1024.cpp'}<=info['source_sha256'].keys()
    for name,digest in info['source_sha256'].items():
        src=(HERE/name).resolve()
        assert src.is_relative_to(HERE.parents[3])
        assert hashlib.sha256(src.read_bytes()).hexdigest()==digest,name
    layouts=['split','interleaved']
    checks=rows('checks')
    assert [r['layout'] for r in checks]==layouts
    for r in checks:
        assert (r['bases'],r['random'],r['gates'])==('2048','12','22240')
        assert 0<=float(r['max_basis_abs'])<1e-13
    if info['check_only']:
        print(out,'scalar oracle checked in both layouts')
        return
    modes=['estimate','measure','patient','exhaustive']
    labels={'avx':'ExactAVX1024','exact':'Exact1024','flat':None,**dict.fromkeys(modes,'FFTW')}
    keys={(str(info['first_seed']+97*s),str(r)) for s in range(3) for r in range(9)}
    assert all(int(k[0])!=23881 for k in keys)
    raw=rows('rows')
    plans=rows('plans')
    summary=rows('summary')
    assert len(raw)==378 and len(plans)==14 and [r['layout'] for r in summary]==layouts
    for r in summary:
        layout=r['layout']
        labels['flat']='Flat/4/R8/S4/R8' if layout=='split' else 'Flat/8/S4/S4/R8'
        selected=[p for p in plans if p['layout']==layout]
        assert {p['method']:p['plan'] for p in selected}==labels
        assert all(0<=float(p['setup_ms'])<math.inf for p in selected)
        groups={}
        errs=[]
        ref={}
        for x in raw:
            if x['layout']!=layout:
                continue
            k=x['seed'],x['round']
            g=groups.setdefault(k,{})
            m=x['method']
            assert m in labels and m not in g and int(x['loops'])>0
            assert int(x['slot'])==len(g)
            assert all(int(x[col]) in info['cpu_affinity'] for col in ['cpu','end_cpu'])
            g[m]=float(x['ns'])
            assert 0<g[m]<math.inf
            e=float(x['rel_l2'])
            d=float(x['fftw_vs_direct'])
            assert 0<=e<1e-10 and 0<=d<1e-10 and d==ref.setdefault(k[0],d)
            if m=='estimate':
                assert e==0
            if m=='avx':
                errs.append(e)
        assert groups.keys()==keys and all(g.keys()==labels.keys() for g in groups.values())
        assert max(errs)==float(r['avx_rel_l2'])
        times={m:median(g[m] for g in groups.values()) for m in labels}
        for m,t in times.items():
            assert float(r[m+'_us'])==t/1000
        best=min(modes,key=times.get)
        assert best==r['best_fftw']
        for name,m in [('fftw',best),('exact','exact'),('flat','flat')]:
            assert float(r[name+'_over_avx'])==median(g[m]/g['avx'] for g in groups.values())
            if m!='flat':
                assert int(r['wins_vs_'+name])==sum(g[m]>g['avx'] for g in groups.values())
    print(out,'verified 378 samples, 27 matched rounds per layout')


if __name__=='__main__':
    if len(sys.argv)<2:
        raise SystemExit('usage: python3 -B audit.py OUTPUT...')
    for dst in map(Path,sys.argv[1:]):
        audit(dst)
