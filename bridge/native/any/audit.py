"""Audit fixed benchmarks, replay runs and historical measurements independently."""
import csv
from collections import defaultdict
import json
import hashlib
from pathlib import Path
from statistics import median
import math
import sys

if not __debug__:
    raise SystemExit("keep assertions enabled")


MODES=('estimate','measure','patient','exhaustive')
VDSP=('vdsp_fft','vdsp_dft')


def audit(directory):
    def rows(key):
        with (directory/(key+'.csv')).open() as f:
            for r in csv.DictReader(f):
                assert None not in r and None not in r.values()
                yield (int(r['n']),r['layout']),r['method'],r
    info=json.loads((directory/'build.json').read_text())
    mode=info.get('mode','archive')
    if mode=='check':
        raise SystemExit(f'{directory} is a correctness check, not a timing archive')
    assert mode in ('direct','replay','archive')
    if mode!='archive':
        assert ('replay_sha256' in info)==(mode=='replay')
    flags=info.get('flags',[])
    avx='-DABFFT_AVX' in flags
    layouts=('split','interleaved') if info['layout']=='both' else (info['layout'],)
    planner=info['planner']
    assert planner in (*MODES,'all')
    fftw=tuple('fftw_'+mode for mode in MODES) if planner=='all' else ('fftw',)
    plans=defaultdict(dict)
    for case,name,r in rows('plans'):
        assert name not in plans[case]
        plans[case][name]=r
    assert set(plans)=={(n,l) for n in info['lengths'] for l in layouts}
    if 'replay_sha256' in info:
        assert hashlib.sha256((directory/'replayed.csv').read_bytes()).hexdigest()==info['replay_sha256']
        frozen={(case,name):r for case,name,r in rows('replayed')}
        for case,group in plans.items():
            for name in ('selected','dedicated','diamond'):
                assert group[name]['tried']=='0' and float(group[name]['search_ms'])==0
                for field in ('code','plan','available'):
                    assert group[name][field]==frozen[case,name][field]
    if 'control_sha256' in info:
        assert hashlib.sha256((directory/'control.csv').read_bytes()).hexdigest()==info['control_sha256']
        control={case:r for case,name,r in rows('control') if name=='selected'}
        for case,group in plans.items():
            for field in ('code','plan'):
                assert group['narrow'][field]==control[case][field]
    training=defaultdict(dict)
    cache={}
    for case,name,r in rows('history'):
        k=int(r['code'])
        history=training[case,name]
        assert int(r['step'])==len(history) and k not in history
        assert 0<=k<int(plans[case][name]['available'])
        key=case,name=='diamond',k
        value=float(r['median_ns'])
        if r['implementation']=='reuse':
            assert cache[key][0]==value and cache[key][1]==r['option']
        else:
            assert key not in cache
            assert median(float(r['ns'+str(i)]) for i in range(5))==value>0
            cache[key]=value,r['option'],r['implementation']
        history[k]=value
    if mode!='archive' or 'replay_sha256' in info:
        assert not training and not cache
    for case,group in plans.items():
        if '-DABFFT_EXACT' in flags and case[0]==1024:
            assert 'exact' in group
        assert {n for n in group if n.startswith('fftw')}==set(fftw),case
        assert {'selected','diamond'}<=group.keys()
        if mode=='direct':
            tuned=avx and case[0] in (1024,65536)
            assert 'dedicated' not in group
            assert group['selected']['code']==('tuned_x86' if tuned else '0')
            if tuned:
                assert group['selected']['available']=='1'
            assert group['diamond']['code']=='0'
        else:
            assert group['selected']['tried']==group['dedicated']['tried']
        if mode!='archive':
            assert ('narrow' in group)==('control_sha256' in info)
            assert ('previous' in group)==(case[0] in (1024,65536))
            assert ('exact' in group)==('-DABFFT_EXACT' in flags and case[0]==1024)
            assert ('avx1024' in group)==(avx and case[0]==1024)
            for r in group.values():
                assert r['tried']=='0' and float(r['search_ms'])==0
                assert r['plan'] and int(r['available'])>0
                assert 0<=float(r['setup_ms'])<math.inf
        if avx and case[0]==1024:
            assert group['avx1024']['plan']=='AVX1024'
        if 'exact' in group:
            assert case[0]==1024 and group['exact']['plan']=='Exact1024'
        for method in fftw:
            t=float(group[method]['setup_ms'])
            assert math.isfinite(t) and t>=0 and int(group[method]['tried'])==0
        for method,r in group.items():
            if not int(r['tried']):
                continue
            h=training[case,method]
            k=int(r['code'])
            assert len(h)==min(info['budget'],int(r['available']))==int(r['tried'])
            assert h[k]==min(h.values())
            assert cache[case,method=='diamond',k][2]==r['plan']
    seeds=[info.get('first_seed',536311)+97*i for i in range(info['seeds'])]
    assert 23881 not in seeds
    keys={(s,r) for s in seeds for r in range(info['rounds'])}
    trial=defaultdict(dict)
    slots=defaultdict(set)
    errors=defaultdict(float)
    direct={}
    for case,name,r in rows('rows'):
        k=int(r['seed']),int(r['round'])
        assert k in keys and k not in trial[case,name] and name in plans[case]
        err=float(r['rel_l2_vs_fftw'])
        ref=float(r['fftw_vs_direct'])
        assert 0<=err<1e-10 and 0<=ref<1e-10
        if name==fftw[0]:
            assert err==0  # FFTW ESTIMATE in four-mode runs
        assert direct.setdefault((case,k[0]),ref)==ref
        errors[case,name]=max(errors[case,name],err)
        trial[case,name][k]=float(r['ns'])/1000
        assert 0<trial[case,name][k]<math.inf and int(r['loops'])>0
        slots[case,k].add(int(r['slot']))
    for case,group in plans.items():
        for k in keys:
            assert slots[case,k]==set(range(len(group)))
        for name in group:
            assert trial[case,name].keys()==keys
    # Choose one reference per case using whole-sample medians. Selecting
    # a different winner in each round would bias the comparison. Preserve
    # the fixed mode order for ties even if the first round was shuffled.
    med={key:median(times.values()) for key,times in trial.items()}
    refs={}
    for case,group in plans.items():
        fastest=min(fftw,key=lambda name:med[case,name])
        ext=min((n for n in (fastest,*VDSP) if n in group),key=lambda name:med[case,name])
        refs[case]=fastest,ext
    summary={}
    for case,name,r in rows('summary'):
        assert (case,name) not in summary
        summary[case,name]=r
        times=trial[case,name]
        winner,ext=refs[case]
        assert int(r['rounds'])==len(keys)
        assert float(r['max_rel_l2_vs_fftw'])==errors[case,name]
        assert math.isclose(float(r['median_us']),med[case,name],abs_tol=6e-9)
        assert r['fastest_external']==ext
        assert math.isclose(float(r['external_us']),med[case,ext],abs_tol=6e-9)
        assert int(r['wins'])==sum(times[k]<trial[case,ext][k] for k in keys)
        pairs=[(ext,'external'),('diamond','diamond'),('dedicated','ordered'),
               ('previous','previous'),('pre_crt','pre_crt')]
        # Single-mode archives from before the comparison have no FFTW columns.
        if mode!='archive' or planner=='all' or 'fastest_fftw' in r:
            assert r['fastest_fftw']==(winner.removeprefix('fftw_') if planner=='all' else planner)
            assert math.isclose(float(r['fftw_us']),med[case,winner],abs_tol=6e-9)
            assert int(r['fftw_wins'])==sum(times[k]<trial[case,winner][k] for k in keys)
            pairs.append((winner,'fftw'))
        for other,col in pairs:
            if other in plans[case]:
                ratio=median(trial[case,other][k]/times[k] for k in keys)
                assert math.isclose(ratio,float(r[col+'_over_method']),abs_tol=6e-8)
            elif mode!='archive':
                assert not r[col+'_over_method']
    assert summary.keys()==trial.keys()
    if mode!='archive' or planner=='all' or (directory/'modes.csv').exists():
        seen=set()
        for case,name,r in rows('modes'):
            expected='selected'
            assert case not in seen and name==expected
            seen.add(case)
            for field in ('median_us','fastest_fftw','fftw_over_method','fftw_wins',
                          'rounds','fastest_external','external_over_method'):
                assert r[field]==summary[case,name][field],(case,field)
            for ref in fftw:
                fftw_mode=ref.removeprefix('fftw_') if planner=='all' else planner
                assert math.isclose(float(r[fftw_mode+'_us']),med[case,ref],abs_tol=6e-9)
                assert float(r[fftw_mode+'_setup_ms'])==float(plans[case][ref]['setup_ms'])
        assert seen==plans.keys()
    report=f'{directory.name} {len(plans)} cases, {len(summary)*len(keys)} paired method samples'
    if training:
        report+=f', {sum(map(len,training.values()))} archived evaluations, {len(cache)} distinct measurements'
    elif mode!='archive':
        report+=f', {mode}'
    print(report)


if __name__=='__main__':
    here=Path(__file__).resolve().parent
    default=[here/'results',here/'revision']
    default.extend(here/name for name in ('four_modes','four_odd','fixed_modes','fixed_odd','x86_modes','x86_odd','avx_modes') if (here/name).exists())
    for folder in (list(map(Path,sys.argv[1:])) or default):
        audit(folder)
