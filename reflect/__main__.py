"""Emit, verify or run a paired FFT. Length is in samples, not an exponent."""

import argparse, io, math, random, sys
from . import plan
from .matrix import check


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", nargs="?", type=int, default=1024)
    p.add_argument("--real", action="store_true", help="real input with n/2+1 output bins")
    p.add_argument("--policy", choices=("short", "direct", "guard", "mixed", "flops"), default="short")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--cpp", action="store_true", help="emit a standalone C++17 header")
    g.add_argument("--slp", action="store_true", help="emit only the ABFMA 3 stream")
    g.add_argument("--proof", action="store_true", help="emit only the annotated certificate")
    g.add_argument(
        "--matrix", action="store_true", help="also check each DFT coefficient with exact integers"
    )
    opts = p.parse_args()
    if not __debug__:
        p.error("enable assertions")
    if opts.n < 2 or opts.n & (opts.n - 1):
        p.error("expected a power of two of at least 2")
    if opts.real and opts.policy in ("mixed", "flops"):
        p.error("real mode supports short, direct or guard")
    if opts.matrix and opts.n > 1024:
        p.error("the demo limits the quadratic matrix check to 1024 samples")
    f = plan(opts.n, real=opts.real, policy=opts.policy)
    if opts.cpp:
        f.write_cpp(sys.stdout)
        return
    if opts.slp or opts.proof:
        sys.stdout.write(f.slp if opts.slp else f.proof)
        return
    print(
        f"N = {f.n:,}   {'real' if f.real else 'complex'}   {f.policy}   exact structural check passed"
    )
    print(
        f"{f.add:,} adds/subtracts + {f.fma:,} FMAs = {f.ops:,} operations ({f.ops + f.fma:,} FLOPs), depth {f.depth}"
    )
    print("ABFMA 3 SHA-256", f.sha256)
    if opts.matrix:
        _, total, _, count = check(io.StringIO(f.slp))
        assert total == f.ops
        print(f"Exact matrix check passed for {count:,} coefficients")
    if not hasattr(math, "fma"):
        p.error("use Python 3.13 or newer for binary64 replay")
    rng = random.Random(12345)
    x = [
        rng.uniform(-1, 1) if f.real else complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
        for _ in range(f.n)
    ]
    y = f(x)
    roots = [
        complex(math.cos(math.tau * j / f.n), math.sin(math.tau * j / f.n)) for j in range(f.n)
    ]
    bins = (
        range(len(y))
        if f.n <= 1024
        else sorted({1, len(y) - 1, *(k * len(y) // 32 for k in range(32))})
    )

    def direct(k):
        terms = [z * roots[(j * k) % f.n] for j, z in enumerate(x)]
        return complex(math.fsum(t.real for t in terms), math.fsum(t.imag for t in terms))

    gold = [direct(k) for k in bins]
    err = math.hypot(*(abs(y[k] - z) for k, z in zip(bins, gold))) / math.hypot(*map(abs, gold))
    print(f"Binary64 vs direct DFT on {len(bins):,}/{len(y):,} bins   relative L2 error {err:.3g}")
    if not err < 1e-10:
        raise ArithmeticError("floating-point check failed")


if __name__ == "__main__":
    main()
