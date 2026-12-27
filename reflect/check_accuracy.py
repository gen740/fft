"""Run with Python 3.13+ from the fft repository root. No dependencies.

Compare every output of a complex Reflect transform to a separate radix-2
positive-exponent transform evaluated with 50-digit decimal arithmetic.
The input is a deterministic binary64 sample. This is not a worst-case bound.
"""
from decimal import Decimal as Dec, getcontext
from pathlib import Path
import argparse
import gc
import math
import random
import sys

sys.path.insert(0, str(Path.cwd()))
from reflect import plan


def reference(x):
    getcontext().prec = 50
    n = len(x)
    bits = n.bit_length() - 1
    result = [None] * n
    for j, z in enumerate(x):
        result[int(f"{j:0{bits}b}"[::-1], 2)] = (Dec(z.real), Dec(z.imag))
    c, s = Dec(-1), Dec(0)
    for level in range(1, bits+1):
        step = 1 << level
        u, v = Dec(1), Dec(0)
        for k in range(step//2):
            for j in range(k, n, step):
                l = j+step//2
                a,b = result[j]
                d,e = result[l]
                p,q = u*d-v*e, u*e+v*d
                result[j] = a+p,b+q
                result[l] = a-p,b-q
            u,v = c*u-s*v,s*u+c*v
        c,s = ((1+c)/2).sqrt(), ((1-c)/2).sqrt()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=[1024,65536])
    parser.add_argument("--policy", default="short", choices=["short","guard"])
    args = parser.parse_args()
    print("n,policy,seed,ops,flops,bins,rel_l2,slp_sha256", flush=True)
    for n in args.sizes:
        assert n >= 2 and n & (n-1) == 0
        rng = random.Random(12345)
        x = [complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in range(n)]
        ref = reference(x)
        if n <= 1024:
            roots = [complex(math.cos(math.tau*j/n),math.sin(math.tau*j/n)) for j in range(n)]
            for k, (a,b) in enumerate(ref):
                terms = [z*roots[j*k%n] for j,z in enumerate(x)]
                direct = complex(math.fsum(z.real for z in terms),math.fsum(z.imag for z in terms))
                assert abs(direct-complex(a,b)) < 1e-11
        f = plan(n,policy=args.policy)
        y = f(x)
        assert len(y) == len(ref) == n
        error = sum((Dec(z.real)-a)**2+(Dec(z.imag)-b)**2 for z,(a,b) in zip(y,ref))
        norm = sum(a*a+b*b for a,b in ref)
        print(f"{n},{args.policy},12345,{f.ops},{f.ops+f.fma},{n},{(error/norm).sqrt():.8E},{f.sha256}",flush=True)
        del f, x, y, ref
        gc.collect()


if __name__ == "__main__":
    main()
