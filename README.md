# Reflect FFT

For a power-of-two complex FFT, [Bridge](BRIDGE.md) and Reflect use $(7/3)N\log_2 N+O(N)$ real operations when each fused multiply-add (FMA) counts as one. The [Linzer–Feig construction](https://doi.org/10.1090/S0025-5718-1993-1159169-0) has leading coefficient $8/3$ under the same convention.

Reflect pairs two real transforms and shares intermediate values across rotations. It keeps Bridge’s $7/3$ coefficient and reduces the linear term. At **1,024 points**, Reflect saves **402 operations** over Bridge (21,838 vs. 22,240).

[**Main paper (14 pages)**](paper/main.pdf) · [LaTeX](paper/main.tex) · [Implementation](reflect/README.md) · [Lean 4 proof](lean/fma/Indexed.lean) · [Prior work](bridge/PRIOR-ART.md) · [FFTW fork](https://github.com/gen740/fftw/tree/reflect/dft/reflect)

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

For $N=2^m$ the output is $X_k=\sum_{j=0}^{N-1} x_j e^{2\pi i jk/N}$, unnormalized and in natural order. A signed real addition, subtraction, multiplication or FMA costs one. Only constants independent of the input are precomputed. All input-dependent corrections and final output scales are included. Reflect uses the default `short` policy.

| N | **Reflect** | Bridge | Linzer–Feig |
|---:|---:|---:|---:|
| 64 | **774** | 796 | 912 |
| 256 | **4,270** | 4,368 | 5,008 |
| 1,024 | **21,838** | 22,240 | 25,488 |
| 4,096 | **106,446** | 108,064 | 123,792 |
| 8,192 | **232,000** | 235,237 | 269,428 |
| 65,536 | **2,314,702** | 2,340,640 | 2,679,696 |

When an FMA counts twice, Reflect uses **40,438 FLOPs** at 1,024 points (3,238 adds or subtracts and 18,600 FMAs). That is 220 more FLOPs than Bridge. [Reflect counts](reflect/reference.csv) · [Baseline counts](bridge/results/counts.csv)

## CPU time at 1,024 points

The [NEON implementation](reflect/neon/README.md) keeps all **21,838 operations** in a single double-precision transform. On an Apple M3 Max, Reflect beat the fastest of four FFTW modes with interleaved data and trailed it with split data. Both layouts were faster than the full Bridge circuit.

| Layout | **Reflect** | Bridge (22,240) | FFTW | FFTW / Reflect |
|---|---:|---:|---:|---:|
| Interleaved | **1.267 µs** | 2.201 µs | 1.439 µs | 1.149× |
| Split | **1.605 µs** | 1.736 µs | 1.410 µs | 0.882× |

Times are medians of 168 matched rounds per layout, excluding planning. Ratios are medians of per-round ratios. The 26,368-operation tiled kernel was fastest on split data at 1.150 µs. [All kernels and raw timings](reflect/neon/README.md#apple-m3-max-results) · [Core i9 Bridge results](bridge/native/any/x86_64/exact/scheduled/README.md) · [Two transforms at once](bridge/native/batch/README.md)

In a [separate sweep from 32 to 8,192 points](reflect/neon/sizes/README.md), interleaved Reflect beat FFTW through 1,024 points. At 2,048 points the fully unrolled code grew to 255 KiB and fell behind FFTW. The tiled kernel was faster at larger sizes.

## Reflect inside FFTW

The [experimental FFTW fork](https://github.com/gen740/fftw/tree/reflect/dft/reflect) adds an optional NEON or AVX2/FMA solver. At **1,024 points**, the following medians time the same forward transform before and after the patch. Each row uses one planning mode, one thread and interleaved complex doubles. Planning time is excluded.

| CPU | Planner | Stock FFTW | Patched FFTW | Reflect selected |
|---|---|---:|---:|---:|
| Apple M3 Max | ESTIMATE | 1.585 µs | 1.250 µs | 10/10 |
| Apple M3 Max | MEASURE | 1.336 µs | 1.246 µs | 10/10 |
| Intel Core i9-9880H | ESTIMATE | 2.812 µs | 2.113 µs | 10/10 |
| Intel Core i9-9880H | MEASURE | 1.471 µs | 1.472 µs | 0/10 |

On the Core i9, MEASURE selected Reflect at 16 and 32 points only. At 16 points the forward median fell from 15.38 to 12.80 ns. On the M3 Max it selected Reflect for both signs in every 1,024-point run. [Table 6 and reproduction steps](paper/README.md#reproduce-table-6) cover both signs and all four planning modes. [Raw data and selected plans](https://github.com/gen740/fftw/tree/4dc458a606685f3fe9fa677357b1e0b3452f0161/dft/reflect/results)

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

## Paper and related work

[**A Complex FFT with Leading Coefficient 7/3 under Unit-Cost Fused Multiply-Add**](paper/main.pdf) presents Bridge and Reflect together. Section 5 extends both to arbitrary lengths. The leading coefficient stays $7/3$ for $N=d2^m$ with fixed odd $d$. The general bound is $O(N\log N)$. Sections 6 and 7 cover the Lean proofs, circuit checks and CPU measurements.

[Build and verify the paper](paper/README.md) · [Earlier drafts](paper/README.md#earlier-drafts) · [Bridge computation graph](BRIDGE.md#bridge-computation-graph) · [Bridge proofs](bridge/SHORT-PROOF.md) · [Bridge CPU benchmarks](BRIDGE.md#how-fast-is-the-22240-operation-circuit) · [Arbitrary-length Lean proof](lean/README.md)

> [!NOTE]
> **AI contribution**
>
> The final circuit was selected by a custom search algorithm developed by the author, without any LLM in the search loop. OpenAI Codex assisted with the search space, candidate implementations, Lean proofs and manuscript. Astra provided implementation support.
