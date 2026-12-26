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
    required={'bench.cpp','../exact_avx.hpp','scheduled.hpp','run.py','audit.py',
              '../../../references.hpp','../../../plan.hpp','../../../kernel.hpp'}
    assert required<=info['source_sha256'].keys()
    for name,digest in info['source_sha256'].items():
        src=(HERE/name).resolve()
        assert src.is_relative_to(HERE.parents[4])
        assert hashlib.sha256(src.read_bytes()).hexdigest()==digest,name
    layouts=['split','interleaved']
    checks=rows('checks')
    assert [r['layout'] for r in checks]==layouts
    for r in checks:
        assert (r['bases'],r['random'],r['gates'])==('2048','12','22240')
        assert r['offset_pairs']=='16'
        assert 0<=float(r['max_basis_abs'])<1e-13
    if info['check_only']:
        print(out,'scalar oracle checked in both layouts')
        return
    assert len(info['cpu_affinity'])==1
    modes=['estimate','measure','patient','exhaustive']
    headers=[line.rsplit(' ',2)[1:] for line in (out/'fftw.txt').read_text().splitlines()
             if line.startswith('fftw-')]
    assert headers==[[l,m] for l in layouts for m in modes]
    labels={'avx':'ExactAVX1024','scheduled':'Scheduled1024',**dict.fromkeys(modes,'FFTW')}
    keys={(str(info['first_seed']+97*s),str(r)) for s in range(3) for r in range(9)}
    assert all(int(k[0]) not in (23881,9043793) for k in keys)
    raw=rows('rows')
    plans=rows('plans')
    summary=rows('summary')
    assert len(raw)==324 and len(plans)==12 and [r['layout'] for r in summary]==layouts
    for r in summary:
        layout=r['layout']
        selected=[p for p in plans if p['layout']==layout]
        assert {p['method']:p['plan'] for p in selected}==labels
        assert all(0<=float(p['setup_ms'])<math.inf for p in selected)
        groups={}
        errs=[]
        ref={}
        loops={}
        exact_errors={}
        for x in raw:
            if x['layout']!=layout:
                continue
            k=x['seed'],x['round']
            g=groups.setdefault(k,{})
            m=x['method']
            assert m in labels and m not in g and int(x['loops'])>0
            assert int(x['loops'])==loops.setdefault(m,int(x['loops']))
            assert int(x['slot'])==len(g)
            assert all(int(x[col]) in info['cpu_affinity'] for col in ['cpu','end_cpu'])
            g[m]=float(x['ns'])
            assert 0<g[m]<math.inf
            e=float(x['rel_l2'])
            d=float(x['fftw_vs_direct'])
            assert 0<=e<1e-10 and 0<=d<1e-10 and d==ref.setdefault(k[0],d)
            if m=='estimate':
                assert e==0
            if m in ('avx','scheduled'):
                assert e==exact_errors.setdefault(k[0],e)
            if m=='scheduled':
                errs.append(e)
        assert groups.keys()==keys and all(g.keys()==labels.keys() for g in groups.values())
        assert loops['avx']==loops['scheduled']
        for seed,round_id in keys:
            if int(round_id)%2:
                assert list(groups[seed,round_id])==list(reversed(groups[seed,str(int(round_id)-1)]))
        assert max(errs)==float(r['scheduled_rel_l2'])
        times={m:median(g[m] for g in groups.values()) for m in labels}
        for m,t in times.items():
            assert float(r[m+'_us'])==t/1000
        best=min(modes,key=times.get)
        assert best==r['best_fftw']
        for name,m in [('fftw',best),('avx','avx')]:
            assert float(r[name+'_over_scheduled'])==median(g[m]/g['scheduled'] for g in groups.values())
            assert int(r['wins_vs_'+name])==sum(g[m]>g['scheduled'] for g in groups.values())
    print(out,'verified 324 samples, 27 matched rounds per layout')


if __name__=='__main__':
    if len(sys.argv)<2:
        raise SystemExit('usage: python3 -B audit.py OUTPUT...')
    for dst in map(Path,sys.argv[1:]):
        audit(dst)
