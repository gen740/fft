"""Read, regenerate and check the frozen ABFMA programs for native comparisons."""
import argparse
import csv
import gzip
import hashlib
import os
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from run import ROOT, circuit
from diamond_cpu import locate, source, sign_program, emit_signed, scan, FIELDS, numerical


def replay_options(description,outputs):
    p = argparse.ArgumentParser(description=description)
    p.add_argument('--out', required=True, type=Path, help='destination for the new CSVs')
    p.add_argument('--sizes', nargs='+', type=int, choices=(1024,65536), default=[1024,65536],
                   help='default: both sizes')
    p.add_argument('--circuits', type=Path,
                   help='read N.slp.gz from this run.py --out directory. By default regenerate missing circuits')
    args = p.parse_args()
    if not __debug__:
        p.error('enable Python assertions')
    if args.circuits is not None:
        for n in args.sizes:
            path = args.circuits / f'{n}.slp.gz'
            if not path.is_file():
                p.error(f'missing {path}')
    for file in outputs:
        if (args.out/file).exists():
            p.error(f"{args.out/file} exists. Use a fresh output directory.")
    args.out.mkdir(exist_ok=True, parents=True)
    return args


def compile_replay(exe):
    subprocess.run([os.environ.get('CXX','clang++'),'-O3','-std=c++20','-ffp-contract=off',
                    '-mcpu=native','-framework','Accelerate',ROOT/'replay.cpp','-o',exe],check=True)


@contextmanager
def checked_slp(m, circuits=None):
    n = 1 << m
    archive = ROOT / 'results'
    path = (archive if circuits is None else circuits) / f'{n}.slp.gz'
    with (archive / 'counts.csv').open() as f:
        row = next(v for v in csv.DictReader(f) if int(v['n']) == n)
    regenerate = circuits is None and not path.is_file()
    with (tempfile.TemporaryFile('w+t', encoding='ascii') if regenerate
          else gzip.open(path, 'rt', encoding='ascii')) as f:
        if regenerate:
            circuit(m, f, False)
            f.seek(0)
        sha = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 20), ''):
            sha.update(chunk.encode('ascii'))
        if sha.hexdigest() != row['slp_sha256']:
            raise ValueError(f'{n}-point circuit does not match the archived SHA-256')
        f.seek(0)
        yield f, int(row['flaps'])


def program(m, circuits=None):
    n = 1 << m
    operations = []
    out = {}
    constants = [1.]
    with checked_slp(m, circuits) as (f, count):
        assert next(f).split() == ['ABFMA', '3', str(n), 'complex']
        for line in f:
            tag,*args = line.split()
            v = list(map(int,args))
            if tag == 'C':
                constants.append(numerical((v[0],tuple(zip(v[1::2],v[2::2])))))
            elif tag == 'D':
                constants.append(constants[v[0]] + constants[v[1]])
            elif tag == 'F':
                operations.append((v[0],v[1],constants[v[2]]))
            elif tag == 'Y':
                k = len(out)//2
                out[v[0]] = k
                out[v[1]] = k+n
            else:
                raise ValueError(tag)
    assert len(out)==2*n and len(operations)==count
    return out,operations
