# Native 1024-point FFT (Apple Silicon)

The full minimum-count straight-line circuit is not suitable for direct lowering to one enormous native function. The generated scalar baseline had tens of thousands of spills/reloads. Here the verified *short* FFTs become NEON codelets and are combined with cache-local Cooley–Tukey tiling. Each vector holds two independent real values, initially adjacent input columns and later adjacent frequencies.

The transform is positive-exponent, unnormalized, natural-order, out-of-place complex double precision with split real and imaginary arrays. Setup and twiddle precomputation are excluded from every timed method. No FFTW library is required to use the native kernel (only to benchmark it).

```cpp
#include "native/fft1024.hpp"

fmafft::FFT1024 fft; // construct once; coefficients are prepared here
fft.transform(real, imag, output_real, output_imag); // four arrays of 1024 doubles
```

The second API, `fmafft::FFT1024AllDiamond`, uses the newly generated short codelets in **all three** factorization stages. The fastest measured mixed layout uses conventional kernels for the first two stages and the exact low-count codelet for the final stage.

## Results (M3 Max, 2026-12-26)

Apple clang 21, macOS 27.3, FFTW 3.3.11 with PATIENT/PRESERVE_INPUT, no planning time cap, single-threaded. Fixed output contract across all methods. Each candidate was measured in randomized order, 21 rounds at each of 3 fresh seeds, after a separate screen. Times exclude construction, planning and validation.

| Method (1024 complex points) | Median µs | Paired speed vs FFTW | Faster rounds |
|---|---:|---:|---:|
| **8×8×16 mixed (FFT1024)** | **1.235** | **1.152×** | **63/63** |
| Same layout, conventional short FFTs | 1.244 | 1.141× | 61/63 |
| 8×8×16 all new codelets | 1.300 | 1.092× | 60/63 |
| **16×8×8 all new codelets (FFT1024AllDiamond)** | **1.327** | **1.066×** | **62/63** |
| Same 16×8×8, conventional short FFTs | 1.625 | 0.876× | 1/63 |
| 8×4×32 all new codelets | 1.328 | 1.069× | 63/63 |
| Same 8×4×32, conventional short FFTs | 1.502 | 0.946× | 2/63 |
| FFTW PATIENT | 1.422 | 1.000× | — |
| Apple Accelerate vDSP | 1.724 | 0.825× | 1/63 |

Layout names are outer/middle/inner radix P/Q/R; execution goes R→Q→P. The three trailing bits in the CSV are the codelet choice for each execution stage (1=new, 0=conventional). In the 16×8×8 layout, replacing the three conventional stages with the exact low-count short codelets produces a 1.225× ratio of medians with an identical tiling scheme. This provides a concrete matched-layout control demonstrating an implementation-level benefit from the short codelets. In the fastest mixed layout, however, the difference relative to conventional kernels is only around 0.75%, and should not be overinterpreted.

**Important distinction:** these are tiled algorithms, not the global 23,120-flap circuit. For example, the all-new 16×8×8 version uses 128×48 + 128×48 + 64×128 = 20,480 flaps in the verified internal transforms. With 1,856 intervening complex rotations at four flaps each, the straightforward tiled arithmetic count is 27,904 flaps. The purpose here is faster execution, not preserving the exact all-length arithmetic upper bound. The original 1024-point low-count circuit remains separately verified.

All timed methods passed full-output direct DFT checks on an impulse and two random inputs per seed, with maximum observed relative L2 error below 1.2e−15. [Basis check](basis.csv) independently compares all 2,048 real scalar basis inputs against analytical DFT coefficients; this is finite numerical validation of the native lowering, not a universal floating-point error bound.

Data:
- [Initial screen](results-explore/summary.csv)
- [Initial independent confirmation](results-confirm/summary.csv)
- [Layout screen](results-layout/summary.csv)
- [Fresh layout confirmation](results-layout-confirm/summary.csv) and [raw measurements](results-layout-confirm/rows.csv)

## Reproduce

From repository root, with Python 3.13+, Apple clang and FFTW available:

```sh
# Generated header is committed; regenerating should give identical bytes.
python3 -B -S native/generate.py > /tmp/diamond_kernels.hpp
cmp native/diamond_kernels.hpp /tmp/diamond_kernels.hpp

# Independent analytical basis check.
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off native/verify_basis.cpp -o /tmp/fft-basis
/tmp/fft-basis

# Paired confirmation of all tested layouts.
python3 -B -S native/run.py /tmp/fft-native-confirm --seeds 913301 913307 913321 --rounds 21 --ms 5 --explore-layout
```

Use FFTW_INCLUDE and FFTW_LIBRARY to supply header/library directories if FFTW is not installed in the Nix store. All source is standalone. Results are specific to this CPU, compiler, layout, size, precision, and setup-excluded latency measurement; no speed claim for arbitrary lengths or other architectures is made.
