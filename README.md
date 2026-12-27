# Reflect FFT

For a power-of-two complex FFT, [Bridge](BRIDGE.md) and Reflect use $(7/3)N\log_2 N+O(N)$ real operations when each fused multiply-add (FMA) counts as one. The [Linzer–Feig construction](https://doi.org/10.1090/S0025-5718-1993-1159169-0) has leading coefficient $8/3$ under the same convention.

Reflect pairs two real transforms and shares intermediate values across rotations. It keeps Bridge’s $7/3$ coefficient and reduces the linear term. At **1,024 points**, that brings the count from **22,240 to 21,838**.

[Reflect paper (4 pages)](paper/reflect.pdf) · [Implementation](reflect/README.md) · [Lean 4 proof](lean/fma/Indexed.lean) · [Prior work](bridge/PRIOR-ART.md) · [Bridge CPU benchmarks](BRIDGE.md#how-fast-is-the-22240-operation-circuit)

## One shared value saves one operation

In this block of the 64-point FFT, two rotations feed two sums. Sharing **D** removes one operation. The next stage absorbs the scale on **B**.

![Before, six operations form B and A. Reflect uses five FMAs to form tB and A.](assets/reflect64.svg)

Here $c=1+t^2$. Squares are inputs. Each circle costs one operation. [Trace wires 714–722 in the generated C++](reflect/README.md#trace-the-64-point-graph).

## Try Reflect

Run from the repository root with Python 3.13 or newer. The generator uses only the standard library.

```sh
python3 -B -m reflect 1024
python3 -B -m reflect 1024 --real
python3 -B -m reflect 64 --matrix
python3 -B -m reflect 64 --cpp > fft64.hpp
```

## Complex FFT counts

For $N=2^m$ the output is $X_k=\sum_{j=0}^{N-1} x_j e^{2\pi i jk/N}$, unnormalized and in natural order. A signed real addition, subtraction, multiplication or FMA costs one. Only constants independent of the input are precomputed. All input-dependent corrections and final output scales are included.

| N | Linzer–Feig | Bridge | Reflect `short` | Saved vs Bridge | Reflect FLOPs |
|---:|---:|---:|---:|---:|---:|
| 64 | 912 | 796 | **774** | 22 | 1,358 |
| 256 | 5,008 | 4,368 | **4,270** | 98 | 7,766 |
| 1,024 | 25,488 | 22,240 | **21,838** | 402 | 40,438 |
| 4,096 | 123,792 | 108,064 | **106,446** | 1,618 | 199,286 |
| 8,192 | 269,428 | 235,237 | **232,000** | 3,237 | 436,122 |
| 65,536 | 2,679,696 | 2,340,640 | **2,314,702** | 25,938 | 4,390,006 |

When an FMA counts twice, Reflect uses **40,438 FLOPs** at 1,024 points (3,238 adds or subtracts and 18,600 FMAs). That is 220 more FLOPs than Bridge. [Reflect counts](reflect/reference.csv) · [Baseline counts](bridge/results/counts.csv)

**CPU time.** On a Core i9-9880H, the 1,024-point Bridge AVX2 kernel took 2.635 µs with interleaved data. The fastest of four FFTW modes took 1.325 µs. [These measurements](bridge/native/any/x86_64/exact/scheduled/README.md) apply to Bridge. Reflect has no comparable timing here.

## Reflect schedule and verification

For every $N=2^m$ with $m\ge3$, [Lean proves](lean/fma/Indexed.lean) that one finite program computes both coordinates of every DFT bin with the following exact gate count.

```math
T_m=\left(\frac73m-\frac{145}{72}\right)N+7-\frac{(-1)^m}{9}.
```

The [proof](lean/fma/README.md#reflect) constructs the circuit over compatible unit roots. Lean derives its rotation coefficients and verifies all output coordinates. The [Python generator](reflect/README.md#one-recurrence) is checked separately at finite sizes. For smaller coefficients at small angles, try `--policy guard`.

Run the circuit tests and compare the generated graphs with the Lean schedule at powers of two from 4 through 16,384. The second command requires Lean 4.35.0.

```sh
python3 -B -m unittest reflect.test_reflect
python3 -B lean/fma/check.py --reflect-audit
```

For an independent check of all 4,194,304 real matrix coefficients of the 1,024-point `short` program, run `python3 -B -m reflect 1024 --matrix`. This checks the ideal coefficients before floating-point rounding and can use substantial memory.

**Floating-point accuracy.** For one seeded complex input per length, `short` in binary64 had relative L2 error $7.35\times10^{-16}$ at 1,024 points and $3.34\times10^{-15}$ at 65,536 points. The [test](reflect/check_accuracy.py) compares all outputs against a separate radix-2 FFT using 50-digit decimal arithmetic. These [sample errors](reflect/accuracy.csv) give no worst-case bound. Reproduce with `python3 -B reflect/check_accuracy.py`.

## Papers and related work

| Construction | Paper | Source |
|---|---|---|
| Reflect · Paired real transforms | [4-page PDF](paper/reflect.pdf) | [LaTeX](paper/reflect.tex) |
| Bridge · Crossed rotations | [7-page PDF](paper/fft.pdf) | [LaTeX](paper/fft.tex) |

[Build both papers](paper/README.md) · [Bridge computation graph](BRIDGE.md#bridge-computation-graph) · [Bridge proofs](bridge/SHORT-PROOF.md) · [Bridge CPU benchmarks](BRIDGE.md#how-fast-is-the-22240-operation-circuit) · [Arbitrary-length Lean proof](lean/README.md)

> [!NOTE]
> **AI contribution**
>
> The final circuit was selected by a custom search algorithm developed by the author, without any LLM in the search loop. OpenAI Codex assisted with the search space, candidate implementations, Lean proofs and manuscript. The papers acknowledge Astra for implementation support.
