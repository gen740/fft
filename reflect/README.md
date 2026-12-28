# Reflect FFT

An FFT construction for powers of two, using the same signed scalar FMA model as [Bridge](../bridge/README.md). It pairs real transforms, moves the sums and differences past two rotations and combines opposite frequencies at the root. It reuses Bridge's scalar primitives and certificate reader. The layout and orientation rules were selected by offline search. The tables ship with the generator and require no training at runtime.

The [Apple arm64 NEON kernel](neon/README.md) computes one 1,024-point complex transform in 21,838 scalar operations. See the [matched comparison](neon/README.md#apple-m3-max-results) with Bridge and FFTW for both memory layouts.

The [FFTW fork](https://github.com/gen740/fftw/tree/reflect/dft/reflect) adds optional Apple arm64 NEON and Linux x86-64 AVX2/FMA plans for both signs. [Table 6](../paper/README.md#reproduce-table-6) compares execution before and after the patch at equal planning effort.

## Trace the 64-point graph

![Two rotations and two sums become five FMAs](../assets/reflect64.svg)

Run `python3 -B -m reflect 64 --cpp` and follow these wires in the complex `short` program.
Here $c=1+t^2$. The inputs $(x,y,w,z)$ are wires 596, 605, 588 and 601 respectively, and $t=\tan(3\pi/32)$.

| Wire | Value |
|---|---|
| 714 | $P=x+ty$ |
| 716 | $S=w+tz$ |
| 720 | $D=P+tS$ |
| 721 | $A=D-(1+t^2)z$ |
| 722 | $tB=D-(1+t^2)x$ |

Expanding the last two rows gives $A=P+(tw-z)$ and $B=(y-tx)+S$.
The sign convention here uses the positive wire 601. It corresponds to replacing $z$ by $-z$ in the general identity below with $\sigma=+1$.
The next stage absorbs the scale on $B$ into its coefficients.

## Run it

Run from the repository root with Python 3.13 or newer and assertions enabled. The length is the number of samples. The output is the unnormalized DFT with **positive** exponent in natural order.

```sh
python3 -B -m reflect 1024
python3 -B -m reflect 1024 --policy guard
python3 -B -m reflect 1024 --policy direct --matrix
python3 -B -m reflect 1024 --real
python3 -B -m reflect 64 --matrix
```

```python
from reflect import plan

fft = plan(1024, policy="guard")
bins = fft([0j, 1+0j] + [0j] * 1022)
print(fft.ops, fft.fma, fft.depth, bins[1])

rfft = plan(1024, real=True)
assert len(rfft([1.0] * 1024)) == 513
```

Building a plan generates and verifies the circuit once. Reuse the callable plan with a sequence of exactly `n` samples. A complex plan returns all `n` bins. A real plan accepts real samples and returns bins 0 through `n/2` inclusive. Supported lengths start at 2. Graphs and proofs are held in memory.

### Generate a C++17 function

```sh
python3 -B -m reflect 1024 --policy guard --cpp > fft1024.hpp
python3 -B -m reflect 1024 --real --cpp > rfft1024.hpp
```

```cpp
#include "fft1024.hpp"
#include "rfft1024.hpp"
#include <array>

int main() {
    std::array<std::complex<double>, 1024> x{}, y{};
    std::array<double, 1024> r{};
    std::array<std::complex<double>, 513> z{};
    x[1] = r[1] = 1.0;
    reflect_fft::fft_1024_guard(x.data(), y.data());
    reflect_fft::rfft_1024_short(r.data(), z.data());
}
```

The standalone header expands the checked scalar program into ordinary additions, subtractions and `std::fma` calls. Coefficients use hexadecimal binary64 literals. Compile without fast math and use `-ffp-contract=off` with Clang or GCC to avoid extra contractions. Code size and compiler cost grow with the whole circuit. The counts below refer to the arithmetic program. They do not predict CPU time or the instruction count of an optimizing compiler.

## Policies at 1,024 points

| Input | Policy | Add/sub | FMA | Total | Ordinary FLOPs | Depth |
|---|---|---:|---:|---:|---:|---:|
| Complex | [Bridge](../bridge/results/counts.csv) | 4,262 | 17,978 | 22,240 | 40,218 | 27 |
| Complex | `short` (default) | 3,238 | 18,600 | **21,838** | 40,438 | 28 |
| Complex | `mixed` | 4,184 | 17,912 | 22,096 | 40,008 | 27 |
| Complex | `flops` | 4,436 | 17,744 | 22,180 | **39,924** | 27 |
| Complex | `guard` | 4,344 | 17,832 | 22,176 | 40,008 | 27 |
| Real | `short` (default) | 1,488 | 8,918 | **10,406** | 19,324 | 24 |
| Real | `guard` | 1,528 | 8,898 | 10,426 | 19,324 | 24 |

`short` targets the fewest scalar operations. `mixed` and `flops` restore some four-point Walsh transforms to plain additions. `guard` starts from `mixed` for complex inputs and `short` for real inputs. It disables paired rotation fusion at small angles ($50k<n$ for the local length $n$) to limit cancellation. For example, at 1,024 complex points it brings the largest coefficient magnitude from about 326 to 15.3. These tradeoffs depend on length and data. Exact algebraic equality does not imply identical floating-point rounding.

## Construction and checks

[graph.py](graph.py) represents cosine and sine components of each real sequence in the nonredundant half-spectrum. For a complex sequence $a+ib$, combining the two real transforms at the top gives $X_{\pm k}=(C_a\mp S_b)+i(C_b\pm S_a)$. Equal rotations commute with a Walsh sum and difference across two independent copies.

[emit.py](emit.py) uses the following identity. Let $P=x+ty$, $Q=y-tx$, $U=z+tw$, $S=w-tz$ and $\sigma=\pm1$. Keep $P,S$ and compute

$$
D=P+\sigma tS,\qquad P+\sigma U=D+\sigma(1+t^2)z,\qquad
t(Q+\sigma S)=D-(1+t^2)x.
$$

This takes five scalar gates including the two retained values. The next merge absorbs the factor $t$. There is a reciprocal variant when $y,w$ are the available operands. [schedule.py](schedule.py) uses the learned truth tables and a parity repair pass to choose retained operands. It checks all required equations and can solve the remaining system by sparse binary elimination.

## One recurrence

Let $N=2^m=4r$. The [generator](graph.py) uses one split into even indices and the two cyclic odd classes $4j+1$ and $4j-1$. The real merge uses a real child at half length and a Walsh-paired child at quarter length. The paired and complex merges each use two such sets of children. The complex root packs the two real lanes together.

Write $R_m$, $B_m$ and $T_m$ for the real, paired and complex costs. With $e=1$ at $m=5$ and zero otherwise, the increments over complete children are as follows for $m\ge4$.

| Merge | Raw gates | Shared gates | Net |
|---|---:|---:|---:|
| Real | $6r-6$ | $1-e$ | $6r-7+e$ |
| Paired | $20r-12$ | $4r-2e$ | $16r-12+2e$ |
| Complex | $20r-16$ | $4r-4-2e$ | $16r-12+2e$ |

The eight-point odd child at length 32 removes one sharing opportunity per copy. The paired and complex increments coincide. Subtracting twice the real increment leaves $4r+2$, so $B_m=T_m=2R_m+N+2$. Substitution eliminates both auxiliary costs once both children have length at least 16.

```math
T_4=124,\quad T_5=316,\quad
T_m=T_{m-1}+2T_{m-2}+14(2^{m-2}-1)\quad(m\ge6).
```

[Lean](../lean/fma/Reflect.lean) derives this recurrence from a schedule that tracks raw gates, shared links and extra eight-point savings separately. Its exact complex cost, including the eight-point base, is

```math
72T_m=(168m-145)2^m+504-8(-1)^m\qquad(m\ge3).
```

Thus the leading coefficient is $168/72=7/3$ and the linear coefficient is $-145/72$. The [two-register counter](count.py) uses only the last two totals. Every `short` plan checks both the graph inventory and the emitted count against it.

Run `python3 -B lean/fma/check.py --reflect-audit` from the repository root with Lean 4.35.0. The optional [audit](audit.py) generates fresh real, paired and complex graphs at each power of two from 4 to 16,384. It solves and checks the orientation constraints and sends the three inventories to Lean for comparison. Python supplies the measurements. Lean checks equality with the model.

The [direct policy](direct.py) assigns one bit per link before checking any equations. Most roles have fixed bits. A level-dependent link takes $q(m)=\lfloor m/2\rfloor\bmod 2$, so $q(m+2)=1-q(m)$. The policy stops on any failed equation. It never falls back to a solver.

[Orientation.lean](../lean/fma/Orientation.lean) proves that this assignment works at every depth for the modeled rows. The audit also compares boundary row multiplicities with Lean. The [all-length circuit theorem](../lean/fma/AllPowers.lean) uses a separate recursive construction with compatible partial outputs. Its [induction](../lean/fma/ReflectCircuit.lean) establishes that the cost is attainable. It does not assume that the graph generator follows the orientation model, or certify the Python source. Each generated circuit has its own exact check. The [NEON checks](neon/README.md#arithmetic-and-implementation-checks) additionally cover register allocation, compiled arithmetic counts and numerical agreement with the scalar schedule.

```sh
python3 -B -m reflect 64 --slp > reflect64.slp
python3 -B -m reflect 64 --proof > reflect64.proof
python3 -B reflect/matrix.py reflect64.slp
python3 -B -m unittest reflect.test_reflect
```

- [verify.py](verify.py) checks each Fourier stage and the mapping from scalar instructions to reference wires, including signs and scales. Use `reflect.validate(open("reflect64.proof"))` to replay the witness.
- [matrix.py](matrix.py) reads only the ABFMA 3 program. It compares every coefficient to the Fourier matrix using exact integer arithmetic. With $h=N/2$, reduce powers of $z$ by $z^h=-1$. Choose a power of two $B$ larger than the propagated coefficient 1-norm of every cleared output difference. Evaluating at $B$ modulo $B^h+1$ is exact for this test. A zero residue gives an integer of magnitude less than the modulus, hence zero, and every signed digit has magnitude below $B$. The matrix has quadratically many entries, and this check can use substantial memory. The CLI limits `--matrix` to 1,024 samples.
- [reference.csv](reference.csv) holds 44 counts and program hashes from the original experiment, including complex and real `short` plans through 8,192 points. The tests also compare to a direct numerical DFT, check plan reuse and reject corrupted signs, constants and output order.
