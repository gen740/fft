"""Reproduce, prove, and run one circuit with only the Python standard library."""
import argparse
import csv
import hashlib
import math
import random
import tempfile

import check
from program import numerical
from run import ROOT, circuit, executable, formula


def evaluate(lines, values):
    """Read a verified ABFMA stream in topological order and return complex bins."""
    n = len(values)
    assert next(lines).split() == ['ABFMA','3',str(n),'complex']
    coeff = [1.]
    wires = [0.] + [v for z in values for v in (z.real, z.imag)]
    def read(i):
        return wires[i] if i > 0 else -wires[-i]
    result = []
    for line in lines:
        op, *fields = line.split()
        args = list(map(int, fields))
        if op == 'C':
            coeff.append(numerical((args[0], tuple(zip(args[1::2], args[2::2])))))
        elif op == 'D':
            a,b = args
            coeff.append(coeff[a] + coeff[b])
        elif op == 'F':
            a,b,c = args
            wires.append(math.fma(read(b), coeff[c], read(a)))
        elif op == 'Y':
            result.append(complex(*map(read,args)))
        else:
            raise ValueError(op)
    assert len(result) == n
    return result


def error(x, y):
    """Independent positive-exponent sums. Keep the large-size check linear."""
    n = len(x)
    bins = range(n) if n <= 1024 else [i*n//32 for i in range(32)] + [1,n-1]
    roots = [complex(math.cos(math.tau*j/n), math.sin(math.tau*j/n)) for j in range(n)]
    def direct(k):
        t = [z * roots[j*k % n] for j,z in enumerate(x)]
        return complex(math.fsum(v.real for v in t),math.fsum(v.imag for v in t))
    gold = [direct(k) for k in bins]
    diff = sum(abs(y[k]-v)**2 for k,v in zip(bins,gold))
    return len(bins), math.sqrt(diff/sum(abs(v)**2 for v in gold))


def main(n):
    m = n.bit_length()-1
    with (ROOT/'results/counts.csv').open() as src:
        row = next(r for r in csv.DictReader(src) if int(r['n'])==n)
    with tempfile.TemporaryFile('w+t',encoding='ascii') as proof:
        circuit(m, proof)
        proof.seek(0)
        counts = check.check(proof)
        add, fma, total = counts[5:8]
        assert counts[0]==n and add+fma==total==formula(m)==int(row['flaps'])
        proof.seek(0)
        sha = hashlib.sha256()
        for line in executable(proof):
            sha.update(line.encode('ascii'))
        assert sha.hexdigest()==row['slp_sha256']
        print(f'N = {n:,}    exact structural check passed    program SHA-256 matches')
        print(f'{add:,} adds/subtracts + {fma:,} FMAs = {total:,} operations ({total+fma:,} FLOPs)')
        print(f"Linzer-Feig count {int(row['reference']):,}    earlier circuit {int(row['previous']):,}")
        rng = random.Random(12345)
        x = [complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in range(n)]
        proof.seek(0)
        y = evaluate(executable(proof),x)
    checked, rel = error(x,y)
    print(f'Binary64 vs direct DFT on {checked:,}/{n:,} bins    relative L2 error {rel:.3g}')
    if not rel < 1e-10:
        raise ArithmeticError('floating-point check failed')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('n', nargs='?', type=int, default=1024, help='power of two from 2 to 65536')
    args = p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    if args.n < 2 or args.n > 65536 or args.n & (args.n-1):
        p.error('expected a power of two from 2 to 65536')
    if not hasattr(math, 'fma'):
        p.error('use Python 3.13 or newer for math.fma')
    main(args.n)
