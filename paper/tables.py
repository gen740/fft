"""Derive both machines' results from the full, paired, four-planner trials."""
import csv
import json
import math
from pathlib import Path
from statistics import median, geometric_mean

if not __debug__:
    raise SystemExit('run with assertions enabled')
here = Path(__file__).resolve().parent
bridge = here.parent/'bridge'
native = bridge/'native/any'
modes = ('fftw_estimate','fftw_measure','fftw_patient','fftw_exhaustive')
layouts = ('split','interleaved')
groups = [('Mac','fixed_modes','fixed_odd'),('Intel','x86_modes','x86_odd'),
          ('Online','four_modes','four_odd')]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rmad(xs):
    m=median(xs)
    return 100*median(abs(x-m) for x in xs)/m


def experiment(name):
    root=native/name
    info=json.loads((root/'build.json').read_text())
    assert info['planner']=='all' and info['rounds']==9 and info['seeds']==3
    assert info['initial']==name.endswith('_modes')
    archive=native/('results' if info['initial'] else 'revision')/'plans.csv'
    if not name.startswith('four_'):
        assert (root/'replayed.csv').read_bytes()==archive.read_bytes()
    plans={(int(p['n']),p['layout'],p['method']):p for p in rows(root/'plans.csv')}
    data={}
    worst={}
    for r in rows(root/'rows.csv'):
        case=int(r['n']),r['layout']
        d=data.setdefault(case,{}).setdefault(r['method'],{})
        key=int(r['seed']),int(r['round'])
        assert key not in d and 0<=float(r['rel_l2_vs_fftw'])<1e-10
        d[key]=float(r['ns'])/1000
        if r['method']=='selected':
            worst[case]=max(worst.get(case,0.),float(r['rel_l2_vs_fftw']))
    assert set(data)=={(n,l) for n in info['lengths'] for l in layouts}
    summary={}
    for (n,layout),d in data.items():
        new=d['selected']
        assert len(new)==27 and all(x.keys()==new.keys() for x in d.values())
        assert plans[n,layout,'selected']['tried']==plans[n,layout,'dedicated']['tried']
        times={m:median(sample.values()) for m,sample in d.items()}
        fftw=min(modes,key=times.get)
        ext=min((m for m in (*modes,'vdsp_fft','vdsp_dft') if m in d),key=times.get)
        def paired(ref,keys=new):
            return [d[ref][k]/new[k] for k in keys]
        first=sorted(new)[:9]
        hold=sorted(new)[9:]
        pick=min(modes,key=lambda m:median(d[m][k] for k in first))
        ratios=paired(fftw)
        same=plans[n,layout,'selected']['code']==plans[n,layout,'dedicated']['code']
        summary[n,layout]=dict(times=times,ext=ext,winner=fftw,
            setup=[float(plans[n,layout,m]['setup_ms']) for m in modes],
            ratio=median(ratios),external=median(paired(ext)),patient=median(paired('fftw_patient')),
            holdout=median(paired(pick,hold)),diamond=median(paired('diamond')),
            direct=times[fftw]/times['selected'],wins=sum(r>1 for r in ratios),
            ordered=median(paired('dedicated')),same=same,
            duplicate=rmad(paired('dedicated')) if same else None,spread=rmad(ratios),
            error=worst[n,layout],near=sum(abs(times[m]/times[fftw]-1)<.01 for m in modes)>1)
    return summary


def fmt(t):
    return f'{t:.4f}' if t<0.1 else f'{t:.3f}' if t<10 else f'{t:.2f}'


def stats(data):
    def wins(tag):
        return sum(r[tag]>1 for r in data.values())
    repeats=[r['duplicate'] for r in data.values() if r['same']]
    return dict(Paired=wins('ratio'),Lower=wins('direct'),Outside=wins('external'),
                Patient=wins('patient'),Held=wins('holdout'),Old=wins('diamond'),
                Same=len(repeats),Repeat=f'{median(repeats):.2f}',Worst=f'{max(repeats):.2f}',
                Spread=f"{median(r['spread'] for r in data.values()):.2f}",
                Ordered=f"{geometric_mean(r['ordered'] for r in data.values()):.3f}",
                Geo=f"{geometric_mean(r['ratio'] for r in data.values()):.3f}",
                Close=sum(r['near'] for r in data.values()),
                Modes=' & '.join(str(sum(r['winner']==m for r in data.values())) for m in modes),
                Setup=' & '.join(f"{sum(r['setup'][i] for r in data.values())/1000:.3f}" for i in range(4)))


def detail(data):
    lines=[]
    for n in sorted({k[0] for k in data}):
        fields=[f'{n:,}']
        for layout in layouts:
            d=data[n,layout]
            for key in ('selected',*modes):
                cell=fmt(d['times'][key])
                if key==d['winner']:
                    cell=r'\textbf{'+cell+'}'
                fields.append(cell)
            fields.append(r'\textcolor{blue}{'+f"{d['ratio']:.2f}"+'}')
        lines.append(' & '.join(fields)+r'\\')
    return '\n'.join(lines)


def avx_report(macro):
    root=native/'avx_modes'
    info=json.loads((root/'build.json').read_text())
    assert info['planner']=='all' and info['search']=='exhaustive' and '-DABFFT_AVX' in info['flags']
    assert info['first_seed']==2171759 and (root/'control.csv').read_bytes()==(native/'results/plans.csv').read_bytes()
    assert info['cpu_affinity']==[6]
    plans={(int(p['n']),p['layout'],p['method']):p for p in rows(root/'plans.csv')}
    data={}
    for r in rows(root/'rows.csv'):
        group=data.setdefault((int(r['n']),r['layout']),{}).setdefault(r['method'],{})
        key=(int(r['seed']),int(r['round']))
        assert key not in group and 0<=float(r['rel_l2_vs_fftw'])<1e-10
        group[key]=float(r['ns'])/1000
    result=[]
    coverage=[]
    wins=[]
    refs=[]
    offsets=[]
    conservative=[]
    for n in sorted(info['lengths']):
        result_row=[f'{n:,}']
        for layout in layouts:
            chosen=plans[n,layout,'selected']
            assert chosen['tried']==chosen['available']
            assert chosen['plan']==plans[n,layout,'dedicated']['plan']
            assert 'AVX' in chosen['plan']
            d=data[n,layout]
            med={m:median(v.values()) for m,v in d.items()}
            best=min(modes,key=med.get)
            primary=d['selected']
            assert len(primary)==27 and all(x.keys()==primary.keys() for x in d.values())
            def ratio(a,b='selected'):
                return median(d[a][k]/d[b][k] for k in primary)
            wins.append(ratio(best)>1)
            refs.append(ratio('narrow'))
            offsets.append(abs(ratio('dedicated')-1)*100)
            baseline=['narrow']
            candidates=['selected','dedicated']
            if n==1024:
                assert chosen['plan']=='AVX1024' and plans[n,layout,'narrow']['plan']=='fixed1024'
                candidates.append('avx1024')
                baseline.append('previous')
            conservative.append(min(ratio(a,b) for a in baseline for b in candidates))
            coverage.append(int(chosen['tried']))
            result_row.extend([fmt(med[m]) for m in ('narrow','selected',best)])
            result_row.extend(f'{x:.3f}' for x in (refs[-1],ratio(best)))
        result.append(' & '.join(result_row)+r'\\')
    assert len(data)==18 and sum(wins)==2
    macro('WideRows','\n'+'\n'.join(result))
    macro('WideGeo',f'{geometric_mean(refs):.3f}')
    macro('WideCases',sum(v>1 for v in refs))
    macro('WideMinimum',f'{min(refs):.3f}')
    macro('WideMaximum',f'{max(refs):.3f}')
    macro('WideOffset',f'{max(offsets):.1f}')
    macro('WideConservative',sum(v>1 for v in conservative))
    macro('WideCandidates',sum(coverage))
    print('Wide',sum(wins),min(conservative),max(offsets),sum(coverage))


def tuned_report(macro):
    root=native/'tuned'
    info=json.loads((root/'build.json').read_text())
    assert info['mode']=='direct' and info['planner']=='all'
    assert info['cpu_affinity']==[6] and info['first_seed']==4381051
    assert info['rounds']==9 and info['seeds']==3 and '-DABFFT_AVX' in info['flags']
    assert (root/'control.csv').read_bytes()==(native/'results/plans.csv').read_bytes()
    plans={(int(p['n']),p['layout'],p['method']):p for p in rows(root/'plans.csv')}
    data={}
    for r in rows(root/'rows.csv'):
        samples=data.setdefault((int(r['n']),r['layout']),{}).setdefault(r['method'],{})
        key=int(r['seed']),int(r['round'])
        assert key not in samples and 0<=float(r['rel_l2_vs_fftw'])<1e-10
        samples[key]=float(r['ns'])/1000
    assert set(data)=={(n,l) for n in (1024,65536) for l in layouts}
    lines=[]
    offsets=[]
    for n in (1024,65536):
        for layout in layouts:
            chosen=plans[n,layout,'selected']
            assert chosen['code']=='tuned_x86' and chosen['tried']=='0'
            assert plans[n,layout,'narrow']['plan']=='fixed'+str(n)
            assert chosen['plan'].startswith('Flat/' if n==1024 else 'Big')
            d=data[n,layout]
            new=d['selected']
            assert len(new)==27 and all(g.keys()==new.keys() for g in d.values())
            med={m:median(v.values()) for m,v in d.items()}
            best=min(modes,key=med.get)
            def ratio(ref):
                return median(d[ref][k]/new[k] for k in new)
            assert plans[n,layout,'previous']['plan']==plans[n,layout,'narrow']['plan']
            offsets.append(abs(median(d['previous'][k]/d['narrow'][k] for k in new)-1)*100)
            if n==65536 and layout=='interleaved':
                macro('TunedWins',sum(d[best][k]>new[k] for k in new))
                macro('TunedPatient',fmt(med['fftw_patient']))
                macro('TunedExhaustive',fmt(med['fftw_exhaustive']))
            avx=fmt(med['avx1024']) if n==1024 else '---'
            fields=[f'{n:,}',layout.capitalize(),fmt(med['narrow']),avx,
                    fmt(med['selected']),fmt(med[best]),best[5:].capitalize(),
                    f"{ratio('narrow'):.3f}",f'{ratio(best):.3f}']
            lines.append(' & '.join(fields)+r'\\')
            print('Tuned',*fields,'old AVX ratio',ratio('avx1024') if n==1024 else None)
    macro('TunedOffset',f'{max(offsets):.1f}')
    macro('TunedRows','\n'+'\n'.join(lines))


def exact_report(macro):
    root=native/'x86_64/exact/results'
    info=json.loads((root/'build.json').read_text())
    assert info['cpu_affinity']==[6] and info['seeds']==3 and info['rounds']==9
    assert not info['check_only'] and info['first_seed']==7281931
    fftw=tuple(m.removeprefix('fftw_') for m in modes)
    methods=('exact','avx','flat',*fftw)
    keys={(info['first_seed']+97*s,r) for s in range(3) for r in range(9)}
    trials={layout:{m:{} for m in methods} for layout in layouts}
    for x in rows(root/'rows.csv'):
        d=trials[x['layout']][x['method']]
        key=int(x['seed']),int(x['round'])
        assert key not in d and 0<float(x['ns'])<math.inf
        assert x['cpu']==x['end_cpu']=='6' and 0<=float(x['rel_l2'])<1e-10
        d[key]=float(x['ns'])
    plans={(p['layout'],p['method']):p['plan'] for p in rows(root/'plans.csv')}
    summary={r['layout']:r for r in rows(root/'summary.csv')}
    checks=rows(root/'checks.csv')
    assert [r['layout'] for r in checks]==list(layouts)
    assert all((r['bases'],r['random'],r['gates'])==('2048','12','22240') for r in checks)
    lines=[]
    for layout,d in trials.items():
        assert plans[layout,'exact']=='Exact1024' and plans[layout,'avx']=='ExactAVX1024'
        assert plans[layout,'flat'].startswith('Flat/')
        assert all(plans[layout,m]=='FFTW' for m in fftw)
        assert all(t.keys()==keys for t in d.values())
        med={m:median(t.values())/1000 for m,t in d.items()}
        best=min(fftw,key=med.get)
        def ratio(ref):
            return median(d[ref][k]/d['avx'][k] for k in keys)
        r=summary[layout]
        assert all(float(r[m+'_us'])==med[m] for m in methods)
        assert best==r['best_fftw'] and ratio(best)==float(r['fftw_over_avx'])
        assert ratio('exact')==float(r['exact_over_avx'])
        fields=[layout.capitalize(),*(fmt(med[m]) for m in ('exact','avx','flat',best)),
                best.capitalize(),f"{ratio('exact'):.3f}",f'{ratio(best):.3f}']
        lines.append(' & '.join(fields)+r'\\')
        print('Exact AVX2',*fields)
    macro('ExactRows','\n'+'\n'.join(lines))


def schedule_report(macro):
    root = native/'x86_64/exact/scheduled'
    def totals(name):
        return {(r['routine'],r['layout']):r for r in rows(root/'strict'/name) if r['block']=='total'}
    stats = totals('metrics.csv')
    regs = totals('registers.csv')
    hardware=[]
    for layout in layouts:
        for routine,name in [('ExactAVX1024','A'),('Scheduled1024','S')]:
            r = stats[routine,layout]
            z = regs[routine,layout]
            assert (z['add_lanes'],z['mul_lanes'],z['fma_lanes'])==('4262','0','17978')
            spills = int(r['spill_bytes'])+int(r['reload_bytes'])
            values = [layout.capitalize(),name,r['peak_live'],r['arith'],z['copies'],r['shuffle'],
                      str(spills),r['load'],r['store']]
            hardware.append(' & '.join(values)+r'\\')
    macro('RegisterRows','\n'+'\n'.join(hardware))
    fftw = tuple(m.removeprefix('fftw_') for m in modes)
    lines=[]
    for build in ('strict','auto'):
        folder = root/build
        pooled = {r['layout']:r for r in rows(folder/'pooled.csv')}
        data = {layout:{} for layout in layouts}
        for i in range(5):
            run = folder/f'run{i+1}'
            meta = json.loads((run/'build.json').read_text())
            assert meta['cpu_affinity']==[6]
            assert ('-fno-slp-vectorize' in meta['flags'])==(build=='strict')
            assert meta['first_seed']==(11522391 if build=='strict' else 9043847)+10000*i
            for x in rows(run/'rows.csv'):
                assert x['cpu']==x['end_cpu']=='6' and 0<=float(x['rel_l2'])<1e-10
                k = i,x['seed'],x['round']
                case = data[x['layout']].setdefault(k,{})
                assert x['method'] not in case
                case[x['method']] = float(x['ns'])
        for layout,cases in data.items():
            assert len(cases)==135 and all(len(t)==6 for t in cases.values())
            med = {m:median(t[m] for t in cases.values())/1000 for m in ('avx','scheduled',*fftw)}
            best = min(fftw,key=med.get)
            ratio = {k:t['avx']/t['scheduled'] for k,t in cases.items()}
            byrun = [median(v for k,v in ratio.items() if k[0]==i) for i in range(5)]
            r = pooled[layout]
            assert all(float(r[m+'_us'])==t for m,t in med.items()) and best==r['best_fftw']
            assert float(r['avx_over_scheduled'])==median(ratio.values())
            limits = f'{min(byrun):.3f}--{max(byrun):.3f}'
            fields = [build.capitalize(),layout.capitalize(),*(fmt(med[m]) for m in ('avx','scheduled',best)),
                      best.capitalize(),f'{median(ratio.values()):.3f}',limits]
            lines.append(' & '.join(fields)+r'\\')
    macro('ScheduleRows','\n'+'\n'.join(lines))


def render():
    lines=[]
    def macro(tag,value):
        lines.append(r'\newcommand{\%s}{%s}'%(tag,value))
    costs=[]
    for row in rows(bridge/'results/counts.csv'):
        if int(row['n']) in (16,32,64,128,1024,4096,65536):
            assert int(row['flaps'])+int(row['fma'])==int(row['flops'])
            costs.append(' & '.join(f"{int(row[k]):,}" for k in 'n reference previous flaps add fma flops'.split())+r'\\')
    macro('CountRows','\n'+'\n'.join(costs))
    main,odds={},{}
    for machine,base,follow in groups:
        a=main[machine]=experiment(base)
        b=odds[machine]=experiment(follow)
        assert (len(a),len(b))==(38,24)
        for label,d in [(machine,a),(machine+'Odd',b)]:
            summary=stats(d)
            print(label,summary)
            for tag,val in summary.items():
                macro(label+tag,val)
            if machine!='Online':
                macro(label+'Rows','\n'+detail(d))
        for layout,tag in zip(layouts,['Split','Packed']):
            for key,subset,n in [('Small',a,1024),('Big',a,65536),('Product',b,323)]:
                r=subset[n,layout]
                stem=machine+tag+key
                for field,method in [('New','selected'),('Best',r['winner']),('Exact','exact'),('Prior','pre_crt')]:
                    if method in r['times']:
                        macro(stem+field,fmt(r['times'][method]))
                macro(stem+'Ratio',f"{r['ratio']:.3f}")
                macro(stem+'Mode',r['winner'].split('_')[1].upper())
    marks=[]
    for x,n in enumerate(sorted({n for n,l in main['Mac']})):
        marks.append(r'\node[rotate=55,anchor=east,font=\scriptsize] at ('+str(x)+',.14) {'+str(n)+'};')
        for label,off,color in [('Mac',-.16,'blue'),('Intel',.16,'amber')]:
            for j,layout in enumerate(layouts):
                ratio=main[label][n,layout]['ratio']
                assert .15<=ratio<3.7,(label,n,layout,ratio)
                shape='circle' if j==0 else 'rectangle'
                marks.append(r'\node['+shape+',draw='+color+',fill='+(color if not j else 'white')+
                             ',inner sep=1.15pt] at ('+str(x+off)+','+f'{ratio:.6f}'+') {};')
    macro('SpeedMarks','\n'+'\n'.join(marks))
    largest=max(r['error'] for group in (main,odds) for d in group.values() for r in d.values())
    m,e=f'{largest:.2e}'.split('e')
    macro('MaxError',m+r'\times 10^{'+str(int(e))+'}')
    apple=rows(native/'mac_load.csv')
    load=[float(r['load1']) for r in apple]
    macro('MacMinLoad',f'{min(load):.1f}')
    macro('MacMaxLoad',f'{max(load):.1f}')
    log=rows(native/'x86_load.csv')
    # Count samples from the beginning of the first measured case until the
    # end of the last one per suite. This includes FFTW planning between cases.
    readings=[]
    for name in ('x86_modes','x86_odd'):
        stamps=rows(native/name/'cpu.csv')
        assert all(int(r['cpu'])==6 for r in stamps)
        assert len(stamps)==(76 if name=='x86_modes' else 48)
        a,b=int(stamps[0]['unix_time']),int(stamps[-1]['unix_time'])
        readings.extend(r for r in log if a<=float(r['unix_time'])<b+1)
    assert readings and all((r['cpu'],r['sibling'])==('6','14') for r in readings)
    for field,tag in [('sibling_busy_pct','Sibling'),('other_busy_pct','Other')]:
        vals=[float(r[field]) for r in readings if r[field]]
        macro(tag+'Busy',f'{sum(vals)/len(vals):.2f}')
    avx_report(macro)
    tuned_report(macro)
    exact_report(macro)
    schedule_report(macro)
    (here/'figures-data.tex').write_text('\n'.join(lines)+'\n')


if __name__=='__main__':
    render()
