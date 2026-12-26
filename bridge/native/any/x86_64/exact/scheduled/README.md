# Scheduling a single 22,240-operation FFT on AVX2

[Header](scheduled.hpp) · [Fixed schedule](schedule.py) · [Measurements](strict/pooled.csv) · [Register trace](strict/registers.csv) · [Block counts](strict/metrics.csv) · [Assembly](strict/kernels.s.gz)

One call transforms 1,024 double-precision complex inputs with a positive exponent. The input and output arrays must each hold 2,048 doubles and be disjoint. Input is preserved. Output is unscaled in natural order. Pass `false` for real and imaginary planes, `true` for alternating real and imaginary components. No FFTW dependency is needed to use the header.

```cpp
#include "scheduled.hpp"
#include <array>
int main() {
    std::array<double,2048> x{}, y{};
    x[0] = 1;
    abfft::Scheduled1024::transform(x.data(), y.data(), false);
    return y[1] != 1 || y[1025] != 0;
}
```

Build with Clang on x86-64 using `-std=c++23 -O3 -mavx2 -mfma -ffp-contract=off -fno-slp-vectorize`. Inspect the emitted instructions again when changing compilers, flags or calling code.

## Where the work moved

* Two 32-point variants with 321 and 291 gates share the dependency pattern of the first 225 gates. We combine two instances of each variant in one four-lane prefix. Each lane retains its own coefficients and signs. The two tails use separate pairs. The original 4,867 four-lane, 1,077 two-lane and 618 scalar arithmetic statements become **5,092, 627 and 618**. Both sums weighted by width equal 22,240.
* Leaf cuts after rows 45, 81 and 179, where applicable, allow values to move to explicit scratch before competing subgraphs need registers. The workspace contains 3,180 doubles. Slots become available after every lane's last consumer. Seven local instruction orders favor final uses of FMA operands, letting Clang reuse destinations. Register numbers are assigned by Clang.
* Selected interleaved input groups and the adjacent-frequency groups in the upper stages use the order 0, 2, 1, 3. Two unpacks then split or combine real and imaginary lanes within 128-bit halves. A few exceptional groups use narrower operations. There is no separate packing pass.

## What actually ran

The strict build links the same assembly that it checks. Each layout and version has **4,262 addition/subtraction lanes and 17,978 FMA lanes**, or 40,218 conventional FLOPs. Only constant preparation is excluded. The source trace matches all signed wires and rounded coefficients to the [frozen scalar program](../gates.txt.gz). See the [circuit proof](../../../../../README.md) for ideal coefficients. Static counts for the strict build follow.

| Quantity per transform | Split before | Split after | Interleaved before | Interleaved after |
|---|---:|---:|---:|---:|
| Peak live named source values | 67 | 18 | 71 | 18 |
| Arithmetic instructions | 6,562 | 6,337 | 6,562 | 6,337 |
| Full XMM or YMM copies | 1,137 | 887 | 1,188 | 959 |
| Selected shuffle instructions | 806 | 866 | 2,580 | 1,704 |
| Annotated spill plus reload bytes | 58,000 | 6,208 | 69,176 | 32,768 |
| SIMD memory reads / writes | 8,444 / 3,528 | 8,217 / 3,116 | 9,746 / 3,677 | 8,707 / 3,537 |
| Summed live register names | 163,100 | 145,669 | 190,344 | 176,536 |
| Boundaries with all 16 names live | 113 | 224 | 196 | 371 |

The live register sum counts XMMn and YMMn as one architectural name immediately before each SIMD instruction. The peak remains 16 and the time spent at that peak, measured in instruction boundaries, increased. The shuffle count covers permutations, shuffles, unpacks, extracts, inserts and blends. Partial moves are recorded separately. Memory operands include scalar instructions using SIMD registers, folded loads and explicit scratch traffic. Spill annotations omit explicit scratch. These are static counts. Hardware register renaming and cache traffic were not measured.

## Matched timings on the Core i9-9880H

Each row pools 135 matched rounds across five fresh processes per layout, using three seeds and nine rounds per seed in each process. Each round warms up and times all six methods, reversing a shuffled order on alternate rounds. The two circuit kernels use equal loop counts. Time excludes FFTW planning. Wisdom is cleared before each mode. We pick the FFTW mode with the lowest pooled execution median using the evaluation data. Times below are medians in µs. Speedup is the median of individual old/new ratios.

| Layout | Earlier AVX2 | Scheduled | Speedup | Faster pairs | FFTW best | Mode |
|---|---:|---:|---:|---:|---:|---|
| Split | 2.750 | 2.543 | 1.081× | 135/135 | 1.343 | PATIENT |
| Interleaved | 2.817 | 2.635 | 1.054× | 118/135 | 1.325 | EXHAUSTIVE |

The five speedup medians range from 1.068 to 1.100 for split and 1.001 to 1.068 for interleaved. The latter includes a near tie. FFTW PATIENT and EXHAUSTIVE differ by less than 1 ns in their pooled interleaved medians. Both FFTW winners were substantially faster than either circuit. The five runs share one binary and the rounds within a process share plans. The [CPU log](strict_cpu.csv) records logical CPU 6 and sibling 14. The sibling's busy fraction peaked at 1% over the one-second samples. All numerical checks use the same kernels as timing. The largest relative L2 difference from FFTW ESTIMATE was below 1.43e-15. See the [basis and alignment checks](strict/run1/checks.csv) and [plans](strict/run1/fftw.txt).

The [ordinary Clang build](auto/pooled.csv) is retained for comparison. Both source circuits still have 22,240 gates. A separate assembly emission with the same flags shows extra addition/subtraction lanes from SLP vectorization, 16 in the earlier implementation and 16 or 27 in the new one. That is why the strict build disables SLP for both. Code placement and process variation affected development timings. We make no causal claim for a single change and no claim about other sizes, CPUs or the arithmetic bound.

## Reproduce

Run here with Python 3.13+ and assertions enabled. The archived checks work without an x86 CPU. The last three commands require x86-64 Linux, Clang, AVX2, FMA3 and double-precision FFTW with headers. Change CPU 6 if needed. The assembly parser targets Clang 21 AT&T output and deliberately rejects unfamiliar instructions.

```sh
python3 -B check_saved.py
python3 -B ../coefficients.py
python3 -B ../../../../../check.py ../../../../../results/1024.proof.gz
work=$(mktemp -d)
taskset -c 6 python3 -B strict.py --out "$work/strict" --runs 5 --assembly "$work/kernels.s"
python3 -B report.py "$work/strict"
taskset -c 6 python3 -B run.py --out "$work/auto"
```

For a custom installation set `CXX`, `FFTW_INCLUDE` and `FFTW_LIBRARY`. For the five ordinary builds, pass seeds 9043847, 9053847, 9063847, 9073847 and 9083847 to `run.py --seed` with separate output directories. The strict build uses five other seed groups. Use `python3 -B ../../monitor.py 6` on another CPU to collect the optional load trace. The strict benchmark checks all 2,048 real coordinate vectors, 12 random inputs and 16 alignment pairs per kernel and layout. Finite tests complement the exact source trace. They do not prove machine-code semantics for every input.
