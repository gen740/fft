# Two simultaneous exact-count transforms

[pair.hpp](pair.hpp) is ARM64 NEON C++20. It evaluates each of the 22,240 scalar gates exactly once per transform, in two SIMD lanes. Input and output are distinct arrays of 4,096 doubles. The real part at index k is `x[2*k+lane]`, and the imaginary part `x[2048+2*k+lane]`. The plan uses stack scratch space and needs no per-call heap allocation or planning.

```cpp
#include "pair.hpp"
abfft::Pair1024::transform(x, y);
```

| Method | µs/transform |
|---|---:|
| Pair1024 | **1.487** |
| FFTW guru (same layout) | 2.462 |
| vDSP (two transforms) | 3.442 |
| FFTW separate contiguous arrays | 1.418 |

The median paired speedup over FFTW guru was 1.65× across 51 holdout rounds in the same input/output layout. FFTW is faster when separate contiguous arrays are already available. Times measure throughput per transform in pairs. [Raw data](final.csv).

The generator checks full gate coverage and dependency order. The independent C++ verifier compares all 2,048 real-coordinate bases per lane and 12 randomized pairs against scalar FMA (signed zero ignored). Max basis component error 3.35e-14.

Run from `bridge/native/batch`. Only the last command requires FFTW and Accelerate. See the [benchmark prerequisites](../README.md).

```sh
work=$(mktemp -d)
python3 -B generate.py | cmp pair.hpp -
python3 -B run_batch.py --check-only
python3 -B run_batch.py --save "$work/final.csv"
```
