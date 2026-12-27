# Reflect FFT

Reflect pairs two real transforms and shares intermediate values across rotations. At **1,024 complex points**, it computes all outputs in **21,838 operations**, saving **402** over [Bridge](BRIDGE.md) when an FMA counts as one.

[Read the Reflect paper (4 pages)](paper/reflect.pdf) · [Implementation](reflect/README.md) · [Lean circuit proof](lean/fma/AllPowers.lean) · [Verified counts](reflect/reference.csv)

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

| N | Bridge | Reflect `short` | Saved | Reflect FLOPs |
|---:|---:|---:|---:|---:|
| 64 | 796 | **774** | 22 | 1,358 |
| 256 | 4,368 | **4,270** | 98 | 7,766 |
| 1,024 | 22,240 | **21,838** | 402 | 40,438 |
| 4,096 | 108,064 | **106,446** | 1,618 | 199,286 |
| 8,192 | 235,237 | **232,000** | 3,237 | 436,122 |

At 1,024 points, 3,238 additions or subtractions and 18,600 FMAs give **40,438 ordinary FLOPs** when each FMA counts twice. Bridge uses 40,218 FLOPs. These counts alone do not predict runtime.

## Reflect schedule and verification

For every $N=2^m$ with $m\ge3$, [Lean proves](lean/fma/Indexed.lean) that one finite program computes both coordinates of every DFT bin with the following exact gate count.

```math
T_m=\left(\frac73m-\frac{145}{72}\right)N+7-\frac{(-1)^m}{9}.
```

The improvement over Bridge is in the linear term. The [proof](lean/fma/README.md#reflect) uses a recursive choice of retained wires and derives the rotation coefficients from compatible unit roots. The [Python generator](reflect/README.md#one-recurrence) is checked separately at finite sizes. For smaller coefficients at small angles, try `--policy guard`.

Run the circuit tests and compare the generated graphs with the Lean schedule at powers of two from 4 through 16,384. The second command requires Lean 4.35.0.

```sh
python3 -B -m unittest reflect.test_reflect
python3 -B lean/fma/check.py --reflect-audit
```

## Papers and related work

| Construction | Paper | Source |
|---|---|---|
| Reflect · Paired real transforms | [4-page PDF](paper/reflect.pdf) | [LaTeX](paper/reflect.tex) |
| Bridge · Crossed rotations | [7-page PDF](paper/fft.pdf) | [LaTeX](paper/fft.tex) |

[Build both papers](paper/README.md) · [Bridge computation graph](BRIDGE.md#bridge-computation-graph) · [Bridge proofs](bridge/SHORT-PROOF.md) · [Bridge CPU benchmarks](BRIDGE.md#how-fast-is-the-22240-operation-circuit) · [Arbitrary-length Lean proof](lean/README.md)

> [!NOTE]
> **AI contribution**
>
> The final circuit was selected by a custom search algorithm developed by the author, without any LLM in the search loop. An LLM assisted in designing the search space and implementing candidate transformations.
