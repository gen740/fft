# FFT with fewer fused arithmetic operations

A complex FFT for power-of-two lengths with **7/3 N log₂ N + O(N)** scalar arithmetic operations: a **12.5% reduction** in the leading coefficient compared with [Linzer–Feig (1993)](https://doi.org/10.1090/S0025-5718-1993-1159169-0).

![T(N) = (7/3 log₂ N − 233/144) N + 5/2 + 19/18 (−1)^m; N = 2^m, m ≥ 4](assets/operation-count.png)

| N | Linzer–Feig | This FFT |
|---:|---:|---:|
| 32 | 372 | **323** |
| 128 | 2,164 | **1,885** |
| 1,024 | 25,488 | **22,240** |
| 65,536 | 2,679,696 | **2,340,640** |

Each scalar add, subtract, multiply or FMA costs one; constants are precomputed. The full unnormalized DFT is returned in natural order. The construction fuses child FFT butterflies, Walsh sums/differences and general-angle rotations.

[Derivation](bridge/README.md) · [Proof](bridge/PROOF.md) · [All counts](bridge/results/counts.csv) · [Prior art](bridge/PRIOR-ART.md)

## Where do the savings come from?

In the 64-point FFT, follow the butterflies for indices **1 and 9**. The first two stages skip eight intermediate values (orange). Four shared values (blue) let the rotations use the retained inputs directly. This group takes **20 operations instead of 24**. Both counts exclude the same 16 final operations.

![Before and after fusion for k = 1 and 9. The three stages change from 8 + 8 + 8 operations to 4 + 6 + 10.](assets/fft64-fusion.png)

For the **full 64-point FFT**, the [earlier construction](bridge/BASE-CASES.md) with leading coefficient 5/2 takes **808** operations. The crossed-rotation circuit takes **796** (226 additions or subtractions and 570 FMAs), saving **12**. The unfused reference circuit takes 912. These are separate comparisons with different baselines.

## How does the saving scale?

In a 256-point FFT, each of the two 64-point odd branches already uses the fusion shown above. Follow the blue lines across the dashed boundary. The final butterflies (U and V) of both children feed the parent's sums and differences (H). Crossing the real and imaginary lanes lets H also fuse with the rotations (R). At 45°, a sum/difference pair (E) replaces R.

![Two 64-point branches feed the 256-point merge. Fusion across the boundary and within the merge saves n/2 + 1 operations at each size n of at least 64.](assets/fft-recursion.png)

For each power of two $n \\ge 64$, the merge costs $7n/2-5$ after fusion. The children have sizes $n/2,n/4,n/4$. Substituting $a n \\log_2 n$ into the recurrence leaves $(3a/2)n$ to pay for the merge at leading order. Thus $3a/2=7/2$, giving **a = 7/3**. The [proof](bridge/PROOF.md) explains why the choices remain compatible at every depth.

### The local identity

The smaller example below shows how one pair of adjacent stages saves a single operation.

![Two lower intermediates are eliminated and one shared intermediate replaces them, reducing eight operations to seven](assets/shared-intermediate.png)

The local identity is known; the crossed-rotation arrangement makes it compatible across recursive boundaries. [Alignment of the general-angle rotations](assets/crossed-rotations.png).

## Performance

M3 Max, complex double precision, one thread, split-complex out-of-place, FFTW PATIENT, setup excluded. Median time per transform (µs).

| Method | 1,024 | 65,536 |
|:---|---:|---:|
| **This FFT** | **1.486** | **286.95** |
| FFTW | 1.825 | 384.98 |
| Apple vDSP | 2.245 | 780.94 |

Paired speedup vs FFTW: **1.22×** (63/63 wins) and **1.35×** (51/51 wins). These tiled native plans trade extra arithmetic for SIMD and memory locality; the exact 22,240-operation circuit runs in 2.329 µs and is slower than FFTW.

[Raw measurements and reproducibility](bridge/native/README.md)

## Implementation

- [fft.hpp](bridge/native/fft.hpp): C++ API.
- [engine.hpp](bridge/native/engine.hpp), [stages.hpp](bridge/native/stages.hpp): fast 1,024-point FFT.
- [plan.hpp](bridge/native/large/next/plan.hpp): fast 65,536-point FFT.
- [exact.hpp](bridge/native/exact.hpp), [pair.hpp](bridge/native/batch/pair.hpp): exact-count scalar-DAG and batched native implementations.
- [bridge.py](bridge/bridge.py), [run.py](bridge/run.py): arithmetic circuit generator.

```cpp
#include "bridge/native/fft.hpp"

abfft::FFT1024 plan;
plan.transform(re, im, out_re, out_im);
```

Use `abfft::FFT65536` for larger inputs. Reuse plans; input and output arrays must not overlap. ARM64 C++20, no external optimizer dependency.

## Verification

- **Exact:** symbolic local identities and independently reconstructed DFT decomposition at all powers of two through 65,536.
- **Independent:** all 4,194,304 real coefficients of the 1,024-point DFT checked in a cyclotomic ring using two prime fields and a rigorous numerator bound.
- **Native:** all 2,048 real coordinate bases and randomized vectors checked; integer phase identities, symbolic codelet coefficients and mutation rejection tested.

```sh
cd bridge
python3 -B check.py results/1024.proof.gz
python3 -B run.py --proof 16 > /tmp/fft65536.proof
python3 -B check.py /tmp/fft65536.proof
python3 -B direct.py 1024
cd native && sh try.sh
```

[Full reproduction](bridge/README.md) · [Native verification](bridge/native/README.md)

This is an explicit arithmetic upper bound, not a proven optimum, conventional FLOP record, or claim of unrestricted asymptotic novelty. Historical priority remains open; small-angle cancellation affects the exact-count circuit's numerical accuracy.

[Appendix: non-power-of-two FFTs (1,000 and 1,536 points)](bridge/appendix/README.md)
