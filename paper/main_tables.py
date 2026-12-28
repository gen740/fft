"""Rebuild the integrated paper's tables and check the recorded operation counts."""
import csv
from pathlib import Path
from statistics import median

from tables import experiment

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def tex_row(*cells):
    return ' & '.join(f'{v:,}' if isinstance(v, int) else v for v in cells) + r'\\'


def macro(name, data):
    return '\\newcommand{\\' + name + '}{%\n' + '\n'.join(data) + '}\n'


def cpu_table():
    native = ROOT/'bridge/native'
    mac = experiment('fixed_modes')
    intel = experiment('x86_modes')
    assert len(mac) == len(intel) == 38
    assert sum(case['ratio'] > 1 for case in mac.values()) == 33
    assert sum(case['ratio'] > 1 for case in intel.values()) == 6
    ops = {(int(r['n']), r['layout'], r['method']): int(r['ops'])
           for r in rows(native/'any/four_counts.csv') if r['experiment'] == 'fixed_modes'}
    data = []
    for row in rows(native/'any/x86_64/exact/scheduled/strict/pooled.csv'):
        assert int(row['pairs']) == 135
        data.append(tex_row('Core i9', row['layout'], 1024, 'Bridge', 22240,
                            f"{float(row['scheduled_us']):.3f}",
                            f"{float(row[row['best_fftw']+'_us']):.3f}",
                            f"{float(row['fftw_over_scheduled']):.3f}"))
    # The three 1,024-point kernels share inputs and FFTW plans within a round.
    checks = {r['symbol']: r for r in rows(ROOT/'reflect/neon/results/instructions.csv')}
    for symbol in ('reflect1024', 'reflect1024_split'):
        count = checks[symbol]
        assert int(count['scalar_gates']) == 2 * (int(count['add_sub_vectors']) +
                                                  int(count['fma_vectors'])) == 21838
    trials = {'split': {}, 'interleaved': {}}
    for r in rows(ROOT/'reflect/neon/results/rows.csv'):
        key = r['seed'], int(r['round'])
        sample = trials[r['layout']].setdefault(r['method'], {})
        assert key not in sample and int(r['loops']) == 2048
        assert float(r['ns']) > 0 and 0 <= float(r['rel_l2']) < 1e-12
        sample[key] = float(r['ns']) / 1000
    modes = ['estimate', 'measure', 'patient', 'exhaustive']
    for name, method, gates in [('Reflect', 'reflect', 21838),
                                ('Bridge', 'bridge', 22240),
                                ('Tiled', 'fast_tile', 26368)]:
        data.append(r'\addlinespace[2pt]')
        for layout, runs in trials.items():
            ours = runs[method]
            seeds = {s for s, _ in ours}
            assert len(seeds) == 8 and set(ours) == {(s, i) for s in seeds for i in range(21)}
            assert all(runs[m].keys() == ours.keys() for m in modes)
            if method != 'reflect':
                assert gates == ops[1024, layout, 'exact' if method == 'bridge' else 'selected']
            best = min((runs[m] for m in modes), key=lambda v: median(v.values()))
            ratio = median(best[k] / t for k, t in ours.items())
            data.append(tex_row('M3 Max', layout, 1024, name, gates,
                                f'{median(ours.values()):.3f}',
                                f'{median(best.values()):.3f}', f'{ratio:.3f}'))

    data.append(r'\addlinespace[2pt]')
    for layout in ('split', 'interleaved'):
        case = mac[65536, layout]
        times = case['times']
        row = next(r for r in rows(native/'any/fixed_modes/summary.csv')
                   if (int(r['n']), r['layout'], r['method']) == (65536, layout, 'selected'))
        assert abs(float(row['fftw_us']) - times[case['winner']]) < 1e-6
        assert abs(float(row['fftw_over_method']) - case['ratio']) < 1e-6
        data.append(tex_row('M3 Max', layout, 65536, 'Tiled',
                            ops[65536, layout, 'selected'], f"{times['selected']:.2f}",
                            f"{times[case['winner']]:.2f}", f"{case['ratio']:.3f}"))

    batch = {}
    for row in rows(native/'batch/final.csv'):
        batch.setdefault(row['method'], {})[row['seed'], row['round']] = float(row['ns'])/1000
    pair = batch['pair']
    assert len(pair) == 51
    assert [round(median(batch[k].values()), 3) for k in
            ('pair', 'fftw_pair', 'fftw_pre_split')] == [1.487, 2.462, 1.418]
    assert round(median(batch['fftw_pair'][k]/v for k, v in pair.items()), 2) == 1.65
    return macro('JointCPU', data)


def planner_table():
    """Read the archived, same-mode comparisons, including fallback plans."""
    modes = ('estimate', 'measure', 'patient', 'exhaustive')
    data = []
    for arch, label, start in [('arm64', 'M3 Max', 5), ('x86_64', 'Core i9', 4)]:
        samples = {}
        for r in rows(HERE/'fftw'/f'{arch}.csv'):
            n, sign, mode = int(r['n']), int(r['sign']), r['mode']
            key = n, sign, mode
            assert key not in samples
            processes = 7 if n > 2048 else 10 if mode in modes[:2] else 3
            assert int(r['processes']) == processes
            assert int(r['pairs']) == 20*processes
            assert 0 <= int(r['reflect_plans']) <= processes
            assert 0 <= float(r['max_relative_l2']) < 1e-12
            assert all(float(r[k]) > 0 for k in ('before_ns', 'after_ns', 'paired_speedup'))
            if mode == 'estimate' and n <= 2048:
                assert int(r['reflect_plans']) == processes
            if n > 2048:
                assert int(r['reflect_plans']) == 0
            samples[key] = r
        assert set(samples) == {(2**m, sign, mode) for m in range(start, 14)
                                for sign in (-1, 1) for mode in (modes if m <= 11 else modes[:2])}
        if data:
            data.append(r'\midrule')
        for m in range(start, 12):
            n = 2**m
            cells = [label if m == start else '', n]
            for mode in modes:
                pair = [samples[n, s, mode] for s in (-1, 1)]
                cells.extend(f"{float(r['paired_speedup']):.3f}" for r in pair)
                if mode != 'estimate':
                    cells.append(sum(int(r['reflect_plans']) for r in pair))
            data.append(tex_row(*cells))
    return macro('JointPlanner', data)


def render():
    bridge = {int(r['n']): r for r in rows(ROOT/'bridge/results/counts.csv')}
    reflect = {int(r['n']): r for r in rows(ROOT/'reflect/reference.csv')
               if r['kind'] == 'complex' and r['policy'] == 'short'}
    recorded = {n: int(r['ops']) for n, r in reflect.items()}
    for r in rows(ROOT/'reflect/accuracy.csv'):
        if r['policy'] == 'short':
            n = int(r['n'])
            assert recorded.get(n, int(r['ops'])) == int(r['ops'])
            recorded[n] = int(r['ops'])

    costs = []
    for m in (4, 5, 6, 8, 10, 12, 13, 16):
        n = 2**m
        row = bridge[n]
        basic, rem = divmod((42*m-19)*n + 27 + (-1)**m, 18)
        assert rem == 0
        b, r = int(row['flaps']), recorded[n]
        assert 144*b == (336*m-233)*n + 360 + 152*(-1)**m
        assert 72*r == (168*m-145)*n + 504 - 8*(-1)**m
        assert 48*(b-r) == 19*n - 216 + 56*(-1)**m
        costs.append(tex_row(n, r, b, basic, int(row['previous']), int(row['reference'])))

    breakdown = []
    for name, row, key in [('Reflect', reflect[1024], 'ops'), ('Bridge', bridge[1024], 'flaps')]:
        add, fma = int(row['add']), int(row['fma'])
        assert add+fma == int(row[key])
        breakdown.append(tex_row(name, add, fma, add+fma, add+2*fma))

    mixed = {}
    for row in rows(HERE/'mixed.csv'):
        n = int(row['n'])
        assert int(row['modular_entries']) == 8*n*n
        assert int(row['flaps']) == sum(int(row[k]) for k in ('add', 'mul', 'fma'))
        mixed[n, row['mode']] = int(row['flaps'])
    counts = []
    for n in (40, 1000, 1536):
        q = n & -n
        saved = (int(bridge[q]['flaps']) - recorded[q]) * (n//q)
        assert mixed[n, 'pfa_new'] - mixed[n, 'pfa_reflect'] == saved
    for mode, method, kernel in [
        ('split', 'Mixed split radix', 'Direct'),
        ('deep', 'Mixed split radix', 'Bridge sharing'),
        ('pfa_old', 'Good--Thomas', 'Walsh'),
        ('pfa_new', 'Good--Thomas', 'Bridge'),
        ('pfa_reflect', 'Good--Thomas', 'Reflect'),
    ]:
        if mode == 'pfa_old':
            counts.append(r'\addlinespace[3pt]')
        counts.append(tex_row(method, kernel, *(mixed[n, mode] for n in (40, 1000, 1536))))
    return (macro('JointCounts', costs) + macro('JointFlops', breakdown)
            + macro('JointMixed', counts) + cpu_table() + planner_table())


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions for count checks.')
    (HERE/'main-data.tex').write_text(render())
