# Single 1,024-point FFT with 22,240 arithmetic gates on AVX2

For the latest [register schedule and strict assembly checks](scheduled/README.md), see the separate comparison with this implementation. The original AVX2 measurement below remains available for replay.

[Generated C++](exact_avx.hpp) · [Fixed generator](generate.py) · [Independent trace](verify.py) · [Results](results/summary.csv) · [Matched trials](results/rows.csv)

One call performs one positive-exponent complex DFT in double precision. It preserves the input, leaves the output unscaled and writes natural frequency order. The two buffers must be disjoint. Use Clang on an x86-64 processor with AVX2 and FMA3. The header works without FFTW.

```cpp
#include "exact_avx.hpp"
#include <array>
#include <cmath>

int main() {
    std::array<double,2048> x{}, y{};
    x[1] = 1;
    abfft::ExactAVX1024::transform(x.data(), y.data(), false);
    return std::abs(y[256]) > 1e-12 || std::abs(y[1024+256] - 1) > 1e-12;
}
```

For two contiguous planes of 1,024 doubles pass `false`. For 1,024 alternating real and imaginary pairs pass `true`. Compile the example with `clang++ -O3 -std=c++23 -mavx2 -mfma -ffp-contract=off example.cpp`. Scratch space is local to the call.

## What stays fixed

The [original program](../../../../results/1024.slp.gz) specifies 4,262 real additions or subtractions and 17,978 FMAs, for 22,240 operations or 40,218 conventional FLOPs. The [mathematical checks](../../../../README.md) certify its ideal coefficients and DFT identity. Any sign changes in the schedule use the sign convention of this circuit. No compensation, scaling or extra transforms are deferred to the caller.

The 16- and 32-point leaves share SIMD lanes across subtransforms. At 64 points, matching subtrees can keep these lanes. Higher joins mostly group neighboring frequencies. For some incomplete groups, compatible gates from two siblings share a vector. The two layouts use different schedules for the leaves. Interleaved input and output are handled directly in the first and last blocks. Storage can be reused after the final consumer of all lanes has returned.

Both generated schedules contain 4,867 four-lane, 1,077 two-lane and 618 scalar arithmetic statements. These account for exactly 22,240 gates. The compiler can further combine statements. See [assembly counts](assembly.csv).

## Timings on the Intel Core i9-9880H

Median execution times in µs for one transform. Each speedup is the median of the 27 paired ratios of the previous implementation to the new one.

| Layout | Original 22,240 | AVX2 22,240 | Speedup | Flat | Best FFTW | Mode |
|---|---:|---:|---:|---:|---:|---|
| Split | 4.150 | 2.659 | 1.561× | 1.474 | 1.336 | EXHAUSTIVE |
| Interleaved | 5.569 | 2.734 | 2.025× | 1.453 | 1.331 | MEASURE |

In all 27 rounds per layout the new kernel beat the original and trailed the best FFTW mode. The separate [Flat kernel](../AVX_NOTES.md) uses 31,744 or 30,208 operations. The old interleaved adaptation converts through two split buffers inside the timed call. The new kernel includes its layout conversions in the timed code as well.

[Build](results/build.json) · [Plans and setup](results/plans.csv) · [FFTW plan descriptions](results/fftw.txt) · [Basis checks](results/checks.csv) · [CPU monitoring](results_cpu.csv)

The tests used one thread on logical CPU 6, warm data and a fresh process per layout. Planning is separate. We cleared wisdom before each of FFTW ESTIMATE, MEASURE, PATIENT and EXHAUSTIVE, then chose the mode with the lowest median execution time on the evaluation data. Each round shuffles all seven methods. The three fresh inputs have nine rounds each. These are measurements of fixed choices on one machine.

## Reproduce

Run from this directory with Python 3.13+ and assertions enabled. The first commands work without compiling native code.

```sh
python3 -B ../../../../check.py ../../../../results/1024.proof.gz
python3 -B coefficients.py
python3 -B generate.py | cmp - exact_avx.hpp
python3 -B verify.py
python3 -B audit.py results
```

`coefficients.py` matches each signed operand and output to the archived program, comparing the byte-pinned [scalar oracle](gates.txt.gz) with half-angle formulas at 90 decimal digits. The maximum observed relative coefficient error was 4.47 × 10⁻¹⁶ or less. This is a rounding check. The trace verifier interprets the generated C++ subset independently, consumes each matching signed scalar gate once and checks every output location in both layouts. It checks the source-level mapping and leaves compiler behavior to the native tests.

On x86-64 Linux, install a C++23 compiler and double-precision FFTW with development headers. Set `CXX`, `FFTW_INCLUDE` and `FFTW_LIBRARY` if needed. Choose an allowed logical CPU on your host.

```sh
work=$(mktemp -d)
taskset -c 6 python3 -B run.py --out "$work/repeat"
python3 -B audit.py "$work/repeat"
cat "$work/repeat/summary.csv"
```

The command first checks all 2,048 real-coordinate basis vectors and 12 random vectors per layout against a direct scalar FMA evaluation, allowing either sign of zero. It then runs the benchmark. Use `--check` to stop after the checks. To record CPU load alongside the benchmark, run `taskset -c 0 python3 -B ../monitor.py 6 > "$work/cpu.csv"` in another shell with the same work directory on a host with two hardware threads per core.

## Compiler output

The tested Clang 21.1.8 build reduced the split kernel from 11,966 to 6,515 floating-point arithmetic instructions per transform. The new split path still contains 11,019 vector moves or broadcasts and 871 rearrangements. The interleaved path uses 12,632 and 2,646, respectively. These are static instruction counts from the unrolled kernels. Operand counts, compiler spill annotations and elapsed cycles measure different things. The earlier row omits the external conversion loop used only for interleaved data. No single source of the remaining gap to FFTW is isolated here.

```sh
"${CXX:-clang++}" -std=c++23 -O3 -march=native -ffp-contract=off -I.. \
    -I"${FFTW_INCLUDE:-/usr/include}" -S bench.cpp -o "$work/kernels.s"
python3 -B assembly.py "$work/kernels.s"
```

This optional script follows the direct calls emitted by this Clang build. Other compiler versions or targets can change the lowering, labels or control flow. The load and store columns count vector instructions with a memory operand. Spill and Reload are bytes in the compiler annotations. They do not measure cache misses or traffic to main memory.
