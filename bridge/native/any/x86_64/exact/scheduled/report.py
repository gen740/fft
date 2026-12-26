"""Pool paired timings from independently planned processes, retaining their ranges."""
import contextlib
import csv
import json
from pathlib import Path
from statistics import median
import sys

from audit import audit

MODES = ('estimate','measure','patient','exhaustive')
METHODS = ('avx','scheduled',*MODES)
FIELDS = ('layout','runs','pairs',*(m+'_us' for m in METHODS),'best_fftw','avx_over_scheduled',
          'min_run_ratio','max_run_ratio','runs_faster','pairs_faster','fftw_over_scheduled',
          'pairs_faster_fftw','max_rel_l2')


def read_csv(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def report(folder):
    dirs = sorted(p for p in folder.glob('run[0-9]*') if p.is_dir())
    assert dirs
    previous = None
    trials = {'split':{}, 'interleaved':{}}
    seeds = set()
    worst = dict.fromkeys(trials,0.)
    strict = None
    for run in dirs:
        with contextlib.redirect_stdout(sys.stderr):
            audit(run)
        meta = json.loads((run/'build.json').read_text())
        assert not meta['check_only']
        seed = meta.pop('first_seed')
        new = {seed+97*s for s in range(3)}
        assert seeds.isdisjoint(new)
        seeds.update(new)
        if previous is not None:
            assert previous==meta
        previous = meta
        strict = '-fno-slp-vectorize' in meta['flags']
        for x in read_csv(run/'rows.csv'):
            layout = x['layout']
            key = (run.name,x['seed'],x['round'])
            data = trials[layout].setdefault(key,{})
            data[x['method']] = float(x['ns'])
            if x['method']=='scheduled':
                worst[layout] = max(worst[layout],float(x['rel_l2']))
    if strict:
        totals = [r for r in read_csv(folder/'registers.csv') if r['block']=='total']
        assert {(r['routine'],r['layout']) for r in totals} == {
            (m,l) for m in ('ExactAVX1024','Scheduled1024') for l in trials}
        for r in totals:
            assert (r['add_lanes'],r['mul_lanes'],r['fma_lanes'])==('4262','0','17978')
    for layout,data in trials.items():
        med = {m:median(t[m] for t in data.values())/1000 for m in METHODS}
        best = min(MODES,key=med.get)
        def ratios(method):
            return {k:t[method]/t['scheduled'] for k,t in data.items()}
        r = ratios('avx')
        f = ratios(best)
        by_run = [median(v for k,v in r.items() if k[0]==run.name) for run in dirs]
        yield (layout,len(dirs),len(data),*med.values(),best,median(r.values()),min(by_run),max(by_run),
               sum(v>1 for v in by_run),sum(v>1 for v in r.values()),median(f.values()),
               sum(v>1 for v in f.values()),worst[layout])


if __name__=='__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit('usage: python3 -B report.py DIRECTORY')
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(FIELDS)
    writer.writerows(report(Path(sys.argv[1])))
