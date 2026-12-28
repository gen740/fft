# Reflect on Apple arm64 NEON

One call computes a 1,024-point complex DFT in double precision. The two NEON lanes share the work of **one transform**. The [scalar schedule](../reference.csv) and both compiled kernels use **21,838 real operations** when each FMA counts as one.

[**32 to 8,192 points**](sizes/README.md) · The size sweep covers both layouts, full Bridge, tiled kernels and four FFTW modes. The fully unrolled interleaved kernel lost its lead over FFTW at 2,048 points.

## Apple M3 Max results

Median time per transform in microseconds, one thread, warm data, out of place. Each ratio is the median of the other method's time divided by Reflect's time in the same round. Values above one favor Reflect. The ratios can differ from the quotient of the two medians.

| Kernel | Gates | Interleaved (µs) | Ratio | Split (µs) | Ratio |
|---|---:|---:|---:|---:|---:|
| **Reflect** | **21,838** | **1.267** | 1.000 | **1.605** | 1.000 |
| Bridge, full circuit | 22,240 | 2.201 | 1.750 | 1.736 | 1.082 |
| Bridge, all three stages tiled | 24,256 | 1.307 | 1.041 | 1.173 | 0.735 |
| Tiled, plain first stage | 26,368 | 1.325 | 1.054 | 1.150 | 0.717 |
| FFTW ESTIMATE | — | 1.621 | 1.288 | 1.843 | 1.153 |
| FFTW MEASURE | — | 1.439 | 1.149 | 1.584 | 0.991 |
| FFTW PATIENT | — | 1.467 | 1.139 | 1.415 | 0.885 |
| FFTW EXHAUSTIVE | — | 1.453 | 1.151 | 1.410 | 0.882 |

With interleaved data Reflect beat the fastest FFTW mode by pooled median (MEASURE) in 160 of 168 rounds. With split data it beat the fastest mode (EXHAUSTIVE) in 5 of 168. Choosing the best FFTW mode independently in each of the eight processes gave paired ratios of 1.130–1.153 interleaved and 0.868–0.893 split. The tiled kernels performed best on split arrays.

[Environment](results/environment.txt) · [All rounds](results/rows.csv) · [Per process](results/processes.csv) · [Summary](results/summary.csv) · [Planning times](results/plans.csv)

A [second run](results/repeat/summary.csv) rebuilt the kernels and repeated the protocol with the same seeds. Interleaved medians were 1.258 µs for Reflect and 1.446 µs for FFTW (PATIENT). Split medians were 1.598 µs and 1.440 µs (EXHAUSTIVE). Both generated assembly files matched the [recorded hashes](results/assembly.sha256).

The [full Bridge kernel](../../bridge/native/exact.hpp) takes split inputs. Its interleaved time includes [conversion in both directions](bridge.cpp). Reflect and the two [tiled kernels](../../bridge/native/fft.hpp) take both layouts directly. The kernels use different schedules and data movement, so the timing gap cannot be attributed solely to the 402 saved gates.

## Use the kernel

Run from the repository root on macOS arm64 with Python 3.13+ and Apple Clang. The generator needs only the Python standard library. FFTW is used by the benchmark only.

```sh
python3 -B reflect/neon/generate.py > reflect.s
clang++ -O3 -std=c++20 -mcpu=native -Ireflect/neon app.cpp reflect.s -o app
```

In `app.cpp`, use one workspace per concurrent call.

```cpp
#include "reflect1024.hpp"

reflect_fft::Neon1024 work;
double input[2048]{}, output[2048]{};
int main() {
    input[0] = 1.0;
    work.interleaved(input, output); // re0, im0, re1, im1, ...
    work.split(input, output);       // re0, ..., re1023, im0, ..., im1023
}
```

Use disjoint input, output and workspace buffers. The [wrapper](reflect1024.hpp) reserves 32 KiB for scratch. Both functions preserve the input and return all bins in natural order, with positive exponent and no normalization.

## Arithmetic and implementation checks

The [generator](generate.py) pins the SHA-256 of the 1,024-point Reflect `short` program. It matches the two real trees by operands, signs and coefficient, packing 8,621 vector operations. The final merge packs 2,298 more, including dedicated pairings at DC and the equal-angle cases. Both lanes contribute to the result. A symbolic replay after register allocation checks all signed operands, coefficients, spills and output wires against the scalar program.

The [binary audit](audit.py) counts instructions through the return in each straight-line symbol. The [linked kernels](results/instructions.csv) each execute 9,300 two-lane fused multiply-adds or subtracts and 1,619 two-lane additions or subtractions. That gives 21,838 scalar gates or 40,438 conventional FLOPs. The interleaved code loads and stores a complex pair in one instruction. Split uses a separate address and lane access for the imaginary part. Total instruction counts including data movement are 29,223 and 33,323 respectively.

For each layout, [the test](benchmark.cpp) compares every output to a scalar replay on all 2,048 real basis inputs and 32 random inputs. [All values matched](results/checks.csv) under floating-point equality, which treats signed zeros as equal. The largest relative L2 discrepancy against FFTW ESTIMATE was 1.704e-15 in these checks and 2.042e-15 in the timed Reflect trials. The [Lean proof](../../lean/fma/README.md) covers the mathematical construction. These additional checks concern the generated implementation.

## Tuning

[Six exploratory sweeps](results/tuning.csv) covered 153 configurations including repeated controls. We varied sign choices (phase), spill priority (style), instruction order (mode), load distance, accumulator reuse (kill), paired loads and stores (combine and mask), scratch layout and early execution of consumers (fire). The generator evolved across sweeps, so compare variants within each sweep. The CSV records exploratory medians. The shipped generator reproduces the final schedule and its interleaved control.

The selected schedule normalizes signs at outputs and mixed-sign root pairs. It favors evicting memory-backed values by 20 virtual instructions of next-use distance. An FMA can overwrite a live accumulator if its next use is more than 40 instructions away, saving it first if necessary. Compared with the same packing and a basic farthest-use allocator without these sign and overwrite rules, the instruction count fell from 30,969 to 29,223. The control took 1.299 µs in the final comparison, a paired ratio of 1.032.

[Two split-layout sweeps](results/split-tuning.csv) compared lane access, zip/extract combinations and whole-buffer conversion. Precomputing the high address bases and using lane loads and stores took 1.576 µs in the second sweep, versus 1.639 µs for conversion. The table above uses a fresh run after selection.

## Reproduce the comparison

Supply absolute paths to the double-precision FFTW header and library directories and a new output directory. Apple command line tools must provide `otool`. Keep assertions enabled.

```sh
export FFTW_INCLUDE="$(pkg-config --variable=includedir fftw3)"
export FFTW_LIBRARY="$(pkg-config --variable=libdir fftw3)"
work=$(mktemp -d)
sh reflect/neon/run.sh "$work/run"
manifest="$PWD/reflect/neon/results/assembly.sha256"
(cd "$work/run" && shasum -a 256 -c "$manifest")
```

[The driver](run.sh) generates the assembly and scalar oracle, builds the binary, audits it, runs the checks and [times eight processes per layout](measure.sh). The layout order alternates across seeds. Each process sets user-interactive QoS, creates four input-preserving FFTW plans in random order and clears wisdom before each plan. FFTW uses BACKWARD for interleaved data and swapped real and imaginary planes for the split guru interface. Planning is excluded.

After one untabulated round, each process runs 21 rounds in randomized method order. All methods in a round use the same random input and the same 128-byte-aligned input and output addresses. Each sample averages 2,048 calls after 128 warmups. Input preservation and agreement with FFTW ESTIMATE are checked outside the timer. [The summary script](summarize.py) checks the trial inventory and computes paired ratios. These measurements describe repeated execution at this size on this machine. Cold starts, batches, other sizes and other processors can give different results.
