# FFT with fewer fused arithmetic operations

An exact FFT construction for complex, power-of-two inputs.

**7/3 N log₂ N + O(N)** scalar arithmetic operations, counting an FMA as one. Compared with Linzer–Feig's 8/3 leading coefficient, this is a **12.5% reduction**.

## 1. Operation count

![T(N) = (7/3 log₂ N − 233/144) N + 5/2 + 19/18 (−1)^m; N = 2^m, m ≥ 4](assets/operation-count.png)

| N | LF (1993) | This FFT |
|---:|---:|---:|
| 32 | 372 | **323** |
| 128 | 2,164 | **1,885** |
| 512 | 11,380 | **9,925** |
| 1,024 | 25,488 | **22,240** |
| 4,096 | 123,792 | **108,064** |
| 65,536 | 2,679,696 | **2,340,640** |

Full complex DFT, natural output order, unnormalized. Each scalar add, subtract, multiply or FMA costs one; signed operands and precomputed input-independent constants are allowed. Not a conventional FLOP count or a machine-instruction count.

Verified symbolically at every power of two through 65,536; an independent exact Fourier-matrix verifier checks all 4,194,304 real coefficients at N = 1,024. The structural proof extends to arbitrary powers of two.

[Mathematical derivation](bridge/README.md) · [Detailed proof](bridge/PROOF.md) · [Exact counts](bridge/results/counts.csv) · [Prior literature](bridge/rotation/prior.md)

## 2. Native performance

Apple M3 Max, double precision, one thread, FFTW PATIENT. Positive exponent, unnormalized, natural order, split complex. Plan construction excluded. All times are medians; the 1,024- and 65,536-point comparisons are separate paired runs.

**1,024 points (µs)**

| Method | Time |
|:---|---:|
| This FFT (tiled) | **1.486** |
| FFTW | 1.825 |
| Apple vDSP | 2.245 |
| Exact 22,240-op circuit | 2.329 |

Tiled variant wins all 63 paired rounds vs FFTW (paired median speedup **1.22×**). The exact global arithmetic circuit is slower. The tiled variant uses more arithmetic to improve memory access and SIMD scheduling.

**65,536 points (µs)**

| Method | Time |
|:---|---:|
| This FFT (tiled) | **286.95** |
| FFTW | 384.98 |
| Apple vDSP | 780.94 |

Wins all 51 paired rounds vs FFTW (paired median speedup **1.35×**). This native plan uses 2,920,448 scalar operations, not the global lower-arithmetic-count construction's 2,340,640.

[Native implementation and reproduction](bridge/native/README.md) · [1,024-point data](bridge/native/final/summary.csv) · [65,536-point data](bridge/native/large/next/results.csv)

## 3. Implementation

- [`fft.hpp`](bridge/native/fft.hpp): public C++ API.
- [`engine.hpp`](bridge/native/engine.hpp) and [`stages.hpp`](bridge/native/stages.hpp): fast 1,024-point implementation and SIMD stages.
- [`large/next/plan.hpp`](bridge/native/large/next/plan.hpp): fast 65,536-point implementation.
- [`tiled/kernels.hpp`](bridge/native/tiled/kernels.hpp): generated short FFT kernels.
- [`exact.hpp`](bridge/native/exact.hpp): native 1,024-point implementation preserving all 22,240 operations.
- [`batch/pair.hpp`](bridge/native/batch/pair.hpp): exact-count SIMD implementation for two transforms.
- [`bridge.py`](bridge/bridge.py) and [`run.py`](bridge/run.py): general arithmetic circuit construction and generator.

## 4. Try it

ARM64 C++20. The headers are self-contained; no optimizer library is required. Each plan is reused across transforms. Input and output arrays must be distinct.

```cpp
#include "bridge/native/fft.hpp"

abfft::FFT1024 plan;
plan.transform(re, im, out_re, out_im);
```

For larger inputs, allocate `abfft::FFT65536` once per worker (it contains scratch space). Run the smoke test on macOS:

```sh
cd bridge/native
sh try.sh
```

## 5. Reproduce the arithmetic result

```sh
cd bridge
python3 -B run.py --slp 10 > /tmp/fft1024.slp
python3 -B check.py results/1024.proof.gz
python3 -B direct.py 1024
```

The last check requires clang++. [More verification commands](bridge/README.md), [1,024-point circuit](bridge/results/1024.slp.gz), [65,536-point circuit](bridge/results/65536.slp.gz).

## Scope and limitations

The candidate contribution is a recursively compatible general-angle fusion of Walsh sums/differences, child FFT butterflies and rotations. The decomposition and many constituent identities are known. Prior-art review has not yet established historical priority or optimality. This is not a claim about unrestricted asymptotic DFT complexity or conventional FLOP records. Small-angle cancellation in the exact-count circuit increases numerical error; the native tiled implementations have separate accuracy checks.

[Earlier complex 5/2 and real-input 5/4 constructions](EARLIER.md) · [Detailed prior-art audit](NOVELTY.md)
