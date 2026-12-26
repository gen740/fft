"""Describe warm timing variability. Run audit.py on complete archives first.

With --csv, stdout contains one record per case and series. Otherwise it
summarizes case statistics with equal case weights, separately by directory.
The relative MAD is 100 * median(abs(x - median(x))) / median(x), with no
Gaussian scaling. Quantiles interpolate at (sample_count - 1) * probability
in sorted samples. A ratio uses one matched seed and round per observation.
The fastest FFTW plan is chosen once per size and layout by overall median.
The repeated plans are diagnostic controls. Jitter also includes input,
cache and clock effects. These statistics cannot identify their causes.
"""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import median
import sys

FFTW = ('fftw', 'fftw_estimate', 'fftw_measure', 'fftw_patient', 'fftw_exhaustive')


def quantile(series, probability):
    values = sorted(series)
    index = probability * (len(values) - 1)
    k = math.floor(index)
    return values[k] + (index - k) * (values[math.ceil(index)] - values[k])


def stats(values):
    x = list(values)
    mid = median(x)
    rmad = 100 * median(abs(v - mid) for v in x) / mid
    return dict(samples=len(x), median=mid, rmad_pct=rmad,
                p90_over_p10=quantile(x, .9)/quantile(x, .1),
                max_over_median=max(x)/mid)


def cases(root):
    labels = defaultdict(dict)
    times = defaultdict(lambda: defaultdict(dict))
    with (root/'plans.csv').open() as f:
        for row in csv.DictReader(f):
            case = int(row['n']), row['layout']
            name = row['method']
            if name in labels[case]:
                raise ValueError(f'{case}: duplicate plan {name}')
            labels[case][name] = row['plan']
    with (root/'rows.csv').open() as f:
        for row in csv.DictReader(f):
            case = int(row['n']), row['layout']
            name = row['method']
            group = times[case][name]
            key = int(row['seed']), int(row['round'])
            value = float(row['ns'])
            if key in group or not 0 < value < math.inf:
                raise ValueError(f'{case}: invalid or duplicate sample {name} {key}')
            group[key] = value
    if not times or times.keys() != labels.keys():
        raise ValueError(f'{root}: plans and measurements do not match')
    for (n, layout), methods in sorted(times.items()):
        plans = labels[n, layout]
        target = 'selected'
        sample = methods[target]
        if methods.keys() != plans.keys() or any(t.keys() != sample.keys() for t in methods.values()):
            raise ValueError(f'{n} {layout}: unpaired data')
        winner = min((m for m in FFTW if m in methods), key=lambda m: median(methods[m].values()))
        for name, trial in methods.items():
            group = 'fastest_fftw' if name == winner else name
            yield dict(n=n, layout=layout, series=group, numerator=name,
                       denominator='', unit='ns', **stats(trial.values()))
        for name in (winner, 'dedicated', 'previous'):
            if name == target or name not in plans:
                continue
            if name != winner and plans[name] != plans[target]:
                continue
            tag = 'fastest_fftw' if name == winner else 'same_' + name
            ratios = [methods[name][key] / value for key, value in sample.items()]
            yield dict(n=n, layout=layout, series=tag+'_over_'+target, numerator=name,
                       denominator=target, unit='ratio', **stats(ratios))


def summary(rows):
    groups = defaultdict(list)
    for row in rows:
        if row['series'] in ('selected', 'fastest_fftw', 'dedicated') or row['denominator']:
            groups[row['series']].append(row)
    print('series                              cases    median    P90     worst   worst case      median P90/P10')
    print('                                relative MAD across cases (%)')
    for series, records in sorted(groups.items()):
        rmad = [r['rmad_pct'] for r in records]
        spread = median(r['p90_over_p10'] for r in records)
        worst = max(records, key=lambda r: r['rmad_pct'])
        case = f"{worst['n']} {worst['layout']}"
        print(f'{series:36s} {len(records):4d} {median(rmad):8.3f} {quantile(rmad,.9):7.3f}'
              f' {max(rmad):8.3f}   {case:19s} {spread:7.4f}')
        if series.startswith('same_'):
            offsets = [100*abs(r['median']-1) for r in records]
            print(f'  absolute median-ratio offset from 1: median {median(offsets):.3f}%, max {max(offsets):.3f}%')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives', nargs='+', type=Path)
    parser.add_argument('--csv', action='store_true', help='emit per-case CSV on stdout')
    args = parser.parse_args()
    writer = None
    for root in args.archives:
        rows = list(cases(root))
        if args.csv:
            if writer is None:
                writer = csv.DictWriter(sys.stdout, ['archive', *rows[0]], lineterminator='\n')
                writer.writeheader()
            writer.writerows(dict(archive=root.name, **r) for r in rows)
        else:
            print(root)
            summary(rows)


if __name__ == '__main__':
    main()
