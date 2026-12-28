"""Check the arbitrary-length construction with both power-of-two kernels.

Use Bluestein for every odd factor above one. The separate mixed-radix
experiment uses radix-three and radix-five leaves. Bridge uses archived
circuits through 65,536 points. Reflect uses the short schedule.
"""
import cmath
from functools import cache
import math
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bridge"))
from bench_native import program
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reflect import plan


@cache
def short_plan(n):
    return plan(n, policy="short")


def reflect(x):
    return list(x) if len(x) == 1 else short_plan(len(x))(x)


@cache
def circuit(n):
    if n > 65536 or n < 2 or n & (n - 1):
        raise ValueError(f"no archived power-of-two circuit for {n}")
    out, gates = program(n.bit_length() - 1)
    return [wire for wire, _ in sorted(out.items(), key=lambda item: item[1])], gates


def bridge(x):
    n = len(x)
    if n == 1:
        return list(x)
    outputs, gates = circuit(n)
    wires = [0.0] + [part for z in x for part in (z.real, z.imag)]

    def read(i):
        return wires[i] if i >= 0 else -wires[-i]

    for a, b, c in gates:
        wires.append(math.fma(c, read(b), read(a)))
    return [complex(read(outputs[k]), read(outputs[k+n])) for k in range(n)]


@cache
def chirp(d, kernel):
    p = 1 << (2*d - 2).bit_length()
    s = [cmath.exp(1j * math.pi * (j*j % (2*d)) / d) for j in range(d)]
    impulse = [0j] * p
    for lag in range(1-d, d):
        impulse[lag % p] = s[abs(lag)].conjugate()
    return s, [z / p for z in kernel(impulse)]


def odd_dft(x, kernel):
    d = len(x)
    if d == 1:
        return list(x)
    s, spectrum = chirp(d, kernel)
    y = kernel([z*w for z, w in zip(x, s)] + [0j] * (len(spectrum) - d))
    conv = kernel([z*w for z, w in zip(y, spectrum)])
    return [s[k] * conv[-k] for k in range(d)]


def transform(x, kernel=bridge):
    n = len(x)
    if not n:
        raise ValueError("empty input")
    q = n & -n
    d = n // q
    rows = [[0j] * d for _ in range(q)]
    for j, z in enumerate(x):
        rows[j % q][j % d] = z
    rows = [odd_dft(row, kernel) for row in rows]
    out = [0j] * n
    for v in range(d):
        for u, z in enumerate(kernel([row[v] for row in rows])):
            out[(u*d + v*q) % n] = z
    return out


def check(n, rng, kernel=bridge):
    x = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(n)]
    roots = [cmath.exp(2j * math.pi * k / n) for k in range(n)]
    ref = [sum(z * roots[j*k % n] for j, z in enumerate(x)) for k in range(n)]
    err = sum(abs(a-b)**2 for a, b in zip(transform(x, kernel), ref, strict=True))
    rel = math.sqrt(err / sum(abs(z)**2 for z in ref))
    if not rel < 1e-10:
        raise ArithmeticError(f"N={n}, relative L2 error {rel}")
    return rel


if __name__ == "__main__":
    sizes = [*range(1, 65), 97, 125, 257, 510, 1000, 1009, 1024, 1536]
    for kernel in (bridge, reflect):
        rng = random.Random(740)
        peak, length = max((check(n, rng, kernel), n) for n in sizes)
        print(f"{kernel.__name__}: {len(sizes)} lengths checked. "
              f"Largest relative L2 error {peak:.3e} at N={length}.")
