# Native ARM64 FFT implementations

All implementations compute the complex, positive-exponent, natural-order, unnormalized DFT. Use distinct input/output arrays. They contain no dependency on the general optimizer.

## API

```cpp
#include "fft.hpp"

abfft::FFT1024 plan;
plan.transform(re, im, out_re, out_im);
```

Use `abfft::FFT65536` for length 65,536; allocate it once on the heap if stack space is limited. `abfft::Bridge1024` uses the all-Bridge configuration. `exact.hpp` provides a native lowering of all 22,240 arithmetic gates at length 1,024; `batch/pair.hpp` preserves those gates while processing two transforms in parallel. See the batch [layout contract](batch/README.md).

## Frozen configurations and measured performance

Apple M3 Max, macOS 27.3, Apple clang 21, double-precision FFTW 3.3.11 PATIENT with input preservation. Single measurement thread, independently selected holdout seeds, shuffled rounds. Setup excluded. Counts distinguish scalar arithmetic operations from SIMD instructions. Results across separate trials are not directly comparable.

### One transform, length 1,024

63 paired rounds over three holdout seeds. Median time in microseconds:

| Method | µs | Paired vs FFTW |
|---|---:|---:|
| Selected mixed | 1.486 | 1.222× |
| Fused all-Bridge | 1.531 | 1.197× |
| Previous native | 1.590 | 1.149× |
| Ordinary same layout | 1.633 | 1.136× |
| FFTW | 1.825 | 1.000× |
| vDSP | 2.245 | 0.825× |
| Exact 22,240 gates | 2.329 | 0.813× |

[Raw data](final/rows.csv), [summary](final/summary.csv). The selected mixed plan beat FFTW 63/63 and the earlier native plan 58/63. Both the general and specialized selection procedures chose the same mask; this is not proof of optimizer-specific benefit. The count-preserving implementation was checked on all 2,048 real coordinate bases and 12 randomized vectors against scalar FMA, with signed zero identified.

### One transform, length 65,536

51 paired rounds on three holdout seeds:

| Method | µs |
|---|---:|
| Scaled65536 | 286.949 |
| Ordinary same layout | 300.378 |
| FFTW | 384.977 |
| vDSP | 780.936 |

Paired speedups vs FFTW 1.353×, vs vDSP 2.804×. The 2,920,448-operation native plan is a different arithmetic circuit from the global 2,340,640-operation construction. [Raw rows](large/next/holdout.csv), [summary](large/next/results.csv), [scalar counts](large/counts.csv).

### Two transforms, length 1,024

The exact 22,240-operation circuit also has a two-lane NEON batch implementation: 1.487 µs per transform, versus 2.462 µs for FFTW guru with the same interleaved-lane layout (1.65×); FFTW is faster on inputs already separated into contiguous arrays (1.418 µs per transform). This is a layout-dependent throughput result, not a single-transform latency result. See [batch details](batch/README.md).

## Verification and reproduction

Run from this directory, keeping assertions enabled. The numerical accuracy benchmark is separate from the exact symbolic coefficient proof.

```sh
sh try.sh
python3 -B verify_exact.py
cd tiled
python3 -B generate.py | cmp - kernels.hpp
python3 -B verify.py
python3 -B verify_stages.py
python3 -B reject.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off demo.cpp -o /tmp/fft-demo
/tmp/fft-demo
cd ../batch
python3 -B run_batch.py --check-only
cd ../large
python3 -B verify.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off next/example.cpp -o /tmp/fft-large
/tmp/fft-large
```

The archived 1024-point holdout benchmark can be rerun from this directory with `python3 -B build.py /tmp/fft-bench`. FFTW and Accelerate are required. Set FFTW_INCLUDE and FFTW_LIBRARY explicitly for non-Nix installations. Do not benchmark concurrently with other CPU-intensive jobs. Raw 65,536-point data can be regenerated from `large/next/test.py` (see its command-line entry point).
