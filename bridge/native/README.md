# Native FFT on Apple Silicon and x86-64

The [fixed-plan benchmark](any/REPRODUCE.md) compares the kernels tuned for Apple M3 Max and Intel Core i9-9880H with all four FFTW planning modes. See the [Apple measurements](any/fixed_modes/modes.csv), [Intel measurements with the same plans](any/x86_modes/modes.csv) and [Intel-specific AVX2 kernels](any/tuned/modes.csv). The tables below describe earlier Apple-only experiments with one FFTW setting.

[fft.hpp](fft.hpp) provides two fixed-size C++20 plans for macOS with Apple Clang and ARM64 NEON. Each computes the full positive-exponent, unnormalized DFT in natural order, matching FFTW_BACKWARD. All inputs and outputs are separate. The transform preserves its input.

```cpp
#include "fft.hpp"
#include <complex>
#include <memory>

void example(const std::complex<double>* x, std::complex<double>* y) {
    abfft::FFT1024 plan;
    plan.transform(x, y);
}
```

The same plan offers three interfaces. Use arrays of N complex numbers for `transform(x, y)`, four arrays of N doubles for `transform(re, im, out_re, out_im)`, or two arrays of 2N doubles ordered Re₀, Im₀, Re₁, Im₁, … for `transform_interleaved(x, y)`. Both interleaved representations use the same kernel. The [NEON load and store](complex_io.hpp) transpose pairs of samples at the boundary. There is no separate packing pass.

Reuse plans across calls. For 65,536 points, create one `auto plan = std::make_unique<abfft::FFT65536>();` per worker. Its mutable workspace brings the object size to 2,915,072 bytes on the test machine. The 1,024-point object occupies 23,040 bytes. Both plans run without FFTW.

For the full 22,240-operation circuit, the [single-transform AVX2 version](any/x86_64/exact/README.md) includes its own verifier and comparison with the original two-lane implementation.

## Matched input and output layouts

[Harness](layouts.cpp) · [Build information](layouts/build.txt) · [Raw samples](layouts/rows.csv) · [Summary](layouts/summary.csv) · [Source hashes](layouts/sources.sha256)

| N | Layout | This plan, µs | FFTW, µs | Paired speedup | Faster rounds |
|---:|:---|---:|---:|---:|---:|
| 1,024 | Split | 1.431 | 1.753 | 1.225× | 51/51 |
| 1,024 | Interleaved | 1.587 | 1.730 | 1.090× | 51/51 |
| 65,536 | Split | 282.415 | 375.938 | 1.365× | 51/51 |
| 65,536 | Interleaved | 263.476 | 273.625 | 1.035× | 42/51 |

Times are medians. Each of three fresh processes ran 17 shuffled rounds using the same aligned input and output buffers per layout. The thread requested user-interactive QoS. Each sample used 4,096 transforms at N = 1,024 or 24 at N = 65,536. Both FFTW plans used PATIENT and PRESERVE_INPUT, with no time limit. The split control uses the guru interface and the interleaved control uses `fftw_plan_dft_1d` with FFTW_BACKWARD. Neither control needs a conversion. All methods were warmed up before each sample. Planning, validation and coefficient creation were excluded. See the hardware and compiler details below.

For 65,536 interleaved points, the three per-process median ratios were 1.011, 1.062 and 1.045. This is a small advantage on one machine. In a separate control within the same experiment, converting interleaved data to split format, running the split plan, then converting back took 2.254 µs and 347.167 µs respectively. Fusing that work into the boundary operations gave paired speedups of 1.392× and 1.304× over explicit conversion.

The two native layouts agreed element for element on all 2,048 real-coordinate basis inputs at N = 1,024, on 20 selected basis inputs at N = 65,536 and on three random vectors per seed and size. The maximum relative L2 discrepancy over both layouts against FFTW on the random inputs was below 4×10⁻¹⁶. These are floating-point tests. Changing the loads and stores leaves the arithmetic counts below unchanged.

```sh
# From bridge/native. Omit --out for the agreement test without FFTW.
python3 -B layouts.py
python3 -B layouts.py --out "$(mktemp -d)/run"
shasum -a 256 -c layouts/sources.sha256
```

## Earlier split-only experiment and arithmetic controls

The following archive predates the interleaved overloads. Its [original hashes](final/frozen.sha256) apply to commit `a131c84`, including the original `engine.hpp`. Times from separate experiments should be compared only against controls in the same experiment.


The [arithmetic construction](../README.md) targets a low scalar operation count. The native plans use its short transforms in a tiled Cooley–Tukey decomposition. They spend extra arithmetic on rotations for SIMD and data locality.

| Implementation | Scalar operations | FLOPs | Median µs | FFTW µs | vDSP µs | Paired speedup vs FFTW | Faster rounds |
|---|---:|---:|---:|---:|---:|---:|---:|
| FFT1024 | 26,368 | 41,216 | 1.486 | 1.825 | 2.245 | 1.222× | 63/63 |
| FFT65536 | 2,920,448 | 4,583,424 | 286.949 | 384.977 | 780.936 | 1.353× | 51/51 |
| [Exact1024](exact.hpp), full arithmetic circuit | 22,240 | 40,218 | 2.329 | 1.825 | 2.245 | 0.813× | 0/63 |

Each scalar add, subtract, multiply or FMA costs one operation. The FLOP column counts a nonunit FMA as two. In Exact1024 the compiler input expresses 20 of the circuit's signed adds as FMAs with unit-magnitude coefficients to combine lanes. Counting these as two as well gives 40,238 FLOPs. The full 2,340,640-operation circuit for 65,536 points has no timing in this table.

- [FFT1024](engine.hpp) runs an ordinary split-radix 16-point stage followed by two 8-point stages with absorbed rotations. The selected mask is 4095 in [selection.hpp](selection.hpp). Its row is `learned` in the [raw data](final/rows.csv) and [summary](final/summary.csv). The same layout without absorbed rotations (`unscaled`) took 1.573 µs. [Counts](tiled/counts.csv) · [Source hashes](final/frozen.sha256).
- [FFT65536](large/next/plan.hpp) uses stages of size 8, 16, 32 and 16. The middle two stages factor into 2×8 and 4×8 with absorbed rotations. Its row is `1_1_0_1_4` in the [raw data](large/next/holdout.csv) and [summary](large/next/results.csv). The ordinary control with matching panel padding (`Ordinary4`) took 300.378 µs. [Counts](large/counts.csv).
- [Two simultaneous 1,024-point transforms](batch/README.md) use a different memory layout and report throughput separately.

## Measurement conditions for the earlier experiment

Apple M3 Max, macOS 27.3, Apple Clang 21, `-O3 -mcpu=native -ffp-contract=off`, explicit FMA intrinsics. The Nix FFTW library reports `fftw-3.3.11-neon` and `clang -O3 -fomit-frame-pointer -mtune=generic -fstrict-aliasing`. This compares the installed NEON build with a CPU-tuned kernel. FFTW used the split-complex guru interface with `FFTW_PATIENT | FFTW_PRESERVE_INPUT` and no planning time cap. Swapping the real and imaginary pointers at both ends selects the positive exponent. Accelerate vDSP used `FFT_INVERSE`.

One measurement thread ran repeated transforms into the same buffers. Setup, planning and validation were excluded. Each of three holdout seeds ran in a fresh process, with method order shuffled in each round. The 1,024 test used 21 rounds per seed, about 5 ms per method and user-interactive QoS. The 65,536 test used 17 rounds, about 8 ms and user-initiated QoS. Core placement and clock rates were uncontrolled.

Speedup is the median of FFTW time divided by candidate time **within each round**. The three per-process median ratios were 1.271, 1.221 and 1.219 for FFT1024 and 1.347, 1.317 and 1.427 for FFT65536. Rounds within a process share a plan, input and machine conditions.

## Verify and reproduce

Run these commands from `bridge/native`. The quick demo compares output and speed against vDSP. The verification commands use Python 3.13+ with assertions enabled and Apple Clang. They do not require FFTW.

```sh
sh try.sh
work=$(mktemp -d)
python3 -B verify_exact.py
python3 -B tiled/generate.py | cmp - tiled/kernels.hpp
python3 -B factors.py | cmp - stages.hpp
python3 -B tiled/verify.py
python3 -B tiled/verify_stages.py
python3 -B tiled/reject.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off -DCHECK_SELECTION tiled/demo.cpp -o "$work/demo"
"$work/demo"
python3 -B batch/run_batch.py --check-only
python3 -B large/verify.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off large/next/example.cpp -o "$work/large"
"$work/large"
```

The [1,024-point basis test](tiled/selected_basis.csv) covers all 2,048 real-coordinate input columns. The maximum relative L2 error for FFT1024 was 2.40×10⁻¹⁶ or less. The 1,024 benchmark checks every output against a compensated direct DFT on an impulse and two random vectors per seed. The 65,536 benchmark checks all outputs against FFTW and 40 frequencies against compensated direct sums on an impulse and one random vector per seed. The respective maximum observed relative L2 errors for FFT65536 were 3.90×10⁻¹⁶ and 3.91×10⁻¹⁶ or less. Those measurements do not bound errors on arbitrary inputs. The [tiled verifier](tiled/README.md) and [large verifier](large/verify.py) separately check the mathematical coefficients and phase identities.

To repeat the timed comparisons, install double-precision FFTW alongside the macOS toolchain. If discovery via Nix fails, set `FFTW_INCLUDE` to the directory containing `fftw3.h` and `FFTW_LIBRARY` to the directory containing `libfftw3.dylib`. Use a fresh output directory.

```sh
work=$(mktemp -d)
python3 -B build.py "$work/1024"
python3 -B large/next/test.py --out "$work/65536"
cat "$work/1024/summary.csv" "$work/65536/results.csv"
```

The 65,536 runner creates a fresh temporary directory when `--out` is omitted and refuses to replace existing CSVs.
