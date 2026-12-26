# Two simultaneous exact-count transforms

[pair.hpp](pair.hpp) is ARM64 NEON C++20. It evaluates each of the 22,240 scalar gates exactly once per transform, in two SIMD lanes. Input and output are distinct arrays of 4,096 doubles; the real part at index k is `x[2*k+lane]`, imaginary part `x[2048+2*k+lane]`. No per-call allocation or planning.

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

51 paired holdout rounds; 1.65× vs FFTW guru with the same input/output layout. FFTW is faster when separate contiguous arrays are already available. These are throughput figures, not single-transform latency. [Raw data](final.csv).

The generator checks full gate coverage and dependency order. The independent C++ verifier compares all 2,048 real-coordinate bases per lane and 12 randomized pairs against scalar FMA (signed zero ignored). Max basis component error 3.35e-14.

```sh
python3 -B generate.py > /tmp/pair.hpp
cmp pair.hpp /tmp/pair.hpp
python3 -B run_batch.py --check-only
python3 -B run_batch.py --save /tmp/final.csv
```
