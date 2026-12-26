# A complex FFT with a 7/3 leading coefficient when FMA counts as one

At **1,024 complex points**, the circuit uses **4,262 real additions or subtractions and 17,978 real FMAs**. That is **22,240 operations**, down from 23,120 in the earlier construction. Counting each FMA as two gives 40,218 ordinary FLOPs.

The idea is to share work across three consecutive stages of a conjugate-pair FFT. The two odd children each leave out half of their final outputs. Their parent uses the surviving values to form the Walsh sums and then shares a temporary between two rotations.

[Paper (PDF)](paper/fft.pdf) · [LaTeX and evidence](paper/README.md) · [Arbitrary-length benchmark](bridge/native/any/README.md)

[Short proof](bridge/SHORT-PROOF.md) · [Lean proofs for 7/3](lean/fma/README.md) · [Full construction](bridge/README.md) · [Prior work](bridge/PRIOR-ART.md) · [Native kernels](bridge/native/README.md) · [AVX2 register schedule](bridge/native/any/x86_64/exact/scheduled/README.md)

## Try it

Run this from the repository root with Python 3.13 or newer. It uses only the standard library.

```sh
python3 -B bridge/demo.py 1024
```

This generates the circuit, checks the exact identities and output order, matches the arithmetic program to its archived SHA-256, and runs it on a random input. The numerical check compares all 1,024 bins with a direct DFT. For a short algebra-only check, run `python3 -B bridge/proof_steps.py --bases`.

The [standalone benchmark](bridge/native/any/REPRODUCE.md) runs fixed implementations tuned for the **Apple M3 Max** and **Intel Core i9-9880H**. It accepts arbitrary positive lengths within the documented limits. Use a C++23 compiler and double-precision FFTW with headers. On Linux with AVX2 and FMA3, add `--avx` for the i9 kernels at 1,024 and 65,536 points.

```sh
d=bridge/native/any
work=$(mktemp -d)
python3 -B "$d/run.py" 257 323 1024 --planner all --out "$work/times"
python3 -B "$d/audit.py" "$work/times"
cat "$work/times/modes.csv"
```

`--planner all` runs FFTW ESTIMATE, MEASURE, PATIENT and EXHAUSTIVE separately. Use `--planner measure` for a quick check. The [reproduction guide](bridge/native/any/REPRODUCE.md) gives the exact commands for both CPUs.

## What the count means

For $N=2^m$ the output is $X_k=\sum_{j=0}^{N-1} x_j e^{2\pi i jk/N}$, unnormalized and in natural order. A signed real addition, subtraction, multiplication or FMA costs one. Only constants independent of the input are precomputed. All input-dependent corrections and final output scales are included.

![T(m) = (7m/3 − 233/144) N + 5/2 + 19/18 (−1)^m for m ≥ 4](assets/operation-count.png)

| N | [Linzer–Feig](https://doi.org/10.1090/S0025-5718-1993-1159169-0) | [Earlier circuit](bridge/BASE-CASES.md) | Crossed rotations | Saved vs earlier circuit |
|---:|---:|---:|---:|---:|
| Leading coefficient of N log₂ N | 8/3 | 5/2 | **7/3** | 6.67% |
| 32 | 372 | 328 | **323** | 5 |
| 64 | 912 | 808 | **796** | 12 |
| 128 | 2,164 | 1,932 | **1,885** | 47 |
| 1,024 | 25,488 | 23,120 | **22,240** | 880 (3.81%) |
| 65,536 | 2,679,696 | 2,463,044 | **2,340,640** | 122,404 (4.97%) |

The coefficient falls by 12.5% relative to 8/3. The finite savings are different because of the linear term. The earlier circuit is a reference implementation in this project. Its 5/2 coefficient is also obtainable by combining known Walsh and FFT constructions. [All counts and hashes](bridge/results/counts.csv).

## Where the saving comes from

Follow indices **1 and 9** in a 64-point transform. The orange nodes mark eight intermediate values we can omit. Four shared values in blue bring the cost of this group from **24 to 20**. Both counts exclude the same 16 final operations.

![Butterflies for k = 1 and 9. The stages change from 8 + 8 + 8 operations to 4 + 6 + 10.](assets/fft64-fusion.png)

For the **full 64-point FFT**, the unfused reference costs 912 operations. The earlier circuit with leading coefficient 5/2 costs 808. The new circuit takes 226 additions or subtractions and 570 FMAs, saving **12 operations relative to 808**.

### The local identity

![Seven signed operations replace eight, keeping all four outputs](assets/shared-intermediate.png)

The local rewrite is known. The difficulty is keeping the right operands available for the **next** rewrite. Crossing the two [real and imaginary rotations](assets/crossed-rotations.png) lets both use the same input order and reduced coefficient. The rotation diagram factors out the common scale. The final butterflies absorb this scale and the signed scale of each secondary output.

### How the saving scales

Each 64-point odd branch in a 256-point FFT already uses fusion. Follow the blue lines across the dashed boundary. Both children’s final butterflies (U and V) feed the parent’s sums and differences (H). The crossed pairing lets H also fuse with the rotations (R). At 45°, a sum and difference pair (E) replaces R.

![The two 64-point branches feed the 256-point merge. Fusion saves n/2 + 1 operations at each merge of size n at least 64.](assets/fft-recursion.png)

At a node of size $n\ge64$, the merge starts at $4n-4$ operations. The child-to-Walsh boundary saves $n/4$, the Walsh-to-rotation boundary saves $n/4-1$, and the equal angle saves two more. Charging the children as full transforms gives

```math
T_m=T_{m-1}+2T_{m-2}+7n/2-5,\qquad n=2^m,\quad T_4=127,\quad T_5=323.
```

Each unit of the leading coefficient contributes $3n/2$ to the merge, hence $(7/2)/(3/2)=7/3$. The [short proof](bridge/SHORT-PROOF.md) derives the coefficient without the special-angle refinement, then shows how to recover the two extra savings.

This is a constructive upper bound in a particular cost model. Optimality and historical priority are open. The conventional FLOP count has leading coefficient **9/2**. Small-angle cancellation affects numerical accuracy in the full circuit. See [stability and independent verification](bridge/README.md#numerical-stability) and [other exact arithmetic models](bridge/PRIOR-ART.md).

### Lean verification

[Run the Lean proofs](lean/fma/README.md) with Lean 4.35.0 and Python 3. They check the Fourier split, the shared butterfly and five-FMA rotation identities, and both operation counts with explicit linear remainders. The count proof uses an abstract schedule. The generated circuits and small base cases have [separate exact checks](bridge/SHORT-PROOF.md).

```sh
python3 lean/fma/check.py
```

## How fast is the 22,240-operation circuit?

The [new register schedule](bridge/native/any/x86_64/exact/scheduled/README.md) retains **22,240 operations even when counting all arithmetic lanes in the linked assembly**. On the i9-9880H it ran in **2.543 µs split and 2.635 µs interleaved**, with paired speedups of 1.081× and 1.054× over the earlier AVX2 schedule compiled with the same flags. The fastest of four FFTW modes took 1.343 and 1.325 µs. [Five-run comparison](bridge/native/any/x86_64/exact/scheduled/strict/pooled.csv)

The [single-transform AVX2 kernel](bridge/native/any/x86_64/exact/README.md) evaluates all 22,240 gates once per 1,024-point transform. On the Core i9-9880H it improved on the original implementation by **1.56× for split arrays** and **2.02× for interleaved input**. The fastest FFTW mode was still about twice as fast. These are paired medians from a [separate run](bridge/native/any/x86_64/exact/results/summary.csv).

```sh
cd bridge/native/any/x86_64/exact
cd scheduled
python3 -B check_saved.py
work=$(mktemp -d)
taskset -c 6 python3 -B strict.py --runs 5 --out "$work/repeat"  # Linux AVX2 + FMA3
python3 -B report.py "$work/repeat"
```

## How fast are the tiled plans?

The **22,240-operation circuit** is slower than FFTW at 1,024 on both machines. Faster decompositions use more arithmetic to improve SIMD utilization and locality. The original tiled 1,024-point plan uses **26,368 operations and 41,216 FLOPs**. An earlier tally missed 16 real additions in each of its 64 plain 16-point transforms. [Corrected count](bridge/native/tiled/verify.py).

The table gives median execution times in µs for one worker, double precision, preserved input and warm buffers. We chose the lowest execution median among four FFTW modes for each length and layout. Planning time is recorded separately. The last column gives the median of 27 paired FFTW/plan ratios. A ratio above one favors our implementation.

| CPU | N | Layout | Plan µs | Best FFTW µs | Mode | FFTW/plan |
|---|---:|---|---:|---:|---|---:|
| M3 Max | 1,024 | Split | 1.329 | 1.620 | EXHAUSTIVE | 1.220× |
| M3 Max | 1,024 | Interleaved | 1.511 | 1.636 | PATIENT | 1.086× |
| M3 Max | 65,536 | Split | 266.25 | 370.10 | PATIENT | 1.376× |
| M3 Max | 65,536 | Interleaved | 269.61 | 278.21 | MEASURE | 1.065× |
| i9-9880H | 1,024 | Split | 1.479 | 1.341 | EXHAUSTIVE | 0.898× |
| i9-9880H | 1,024 | Interleaved | 1.420 | 1.320 | PATIENT | 0.931× |
| i9-9880H | 65,536 | Split | 250.49 | 249.33 | EXHAUSTIVE | 0.995× |
| i9-9880H | 65,536 | Interleaved | 215.49 | 222.33 | EXHAUSTIVE | 1.032× |

The [M3 Max results](bridge/native/any/fixed_modes/modes.csv) come from the original two-lane replay. In the [separate i9 run](bridge/native/any/tuned/modes.csv), the [fixed AVX2 kernels](bridge/native/any/x86_64/AVX_NOTES.md) ran 1.68–1.79× as fast as the same two-lane plans in paired measurements. They beat the best FFTW mode only for 65,536 interleaved points. The 1,024-point kernels use 31,744 operations for split data and 30,208 for interleaved data.

In the earlier comparison across 19 lengths and two layouts, the same frozen two-lane selections beat the fastest tested FFTW mode by paired median in **33/38** cases on the [M3 Max](bridge/native/any/fixed_modes/modes.csv) and **6/38** on the [i9](bridge/native/any/x86_modes/modes.csv). The median relative MAD of paired times for identical plan instances was 1.99% on the Mac and 0.31% on the i9. Small margins are uncertain. The [first AVX2 comparison](bridge/native/any/avx_modes/modes.csv) and [odd-product revision](bridge/native/any/x86_odd/modes.csv) were performed separately after seeing weaknesses in the original suite. The [paper](paper/fft.pdf) reports both layouts and the limitations of these measurements.

## C++ on Apple Silicon

```cpp
#include "bridge/native/fft.hpp"
#include <array>
#include <complex>

int main() {
    std::array<std::complex<double>, 1024> x{}, y{};
    x[1] = 1.0;
    abfft::FFT1024 plan;
    plan.transform(x.data(), y.data());  // y[256] is approximately +i
    return std::abs(y[256] - std::complex<double>{0, 1}) > 1e-12;
}
```

Compile with Apple Clang on macOS using `-std=c++20 -O3 -mcpu=native -ffp-contract=off`. Reuse the plan. Inputs and outputs must be disjoint. The same plan accepts `plan.transform(re, im, out_re, out_im)`. For 65,536 points use `std::make_unique<abfft::FFT65536>()` once per worker because the plan owns about 2.9 MB of workspace and coefficients.

```sh
sh bridge/native/try.sh                   # quick comparison with vDSP
python3 -B bridge/native/layouts.py       # check both layouts without FFTW
```

[Independent matrix check](bridge/README.md#reproduce-the-exact-counts-and-proofs) · [Proof for the generated wiring](bridge/PROOF.md) · [Mixed lengths, including 1,000 and 1,536](bridge/appendix/README.md)

## Separate Lean proof for arbitrary lengths

The [Lean 4 proof](lean/README.md) verifies exact DFT outputs for every positive length and an upper bound on work in the Big O Speedrun abstract machine. Run `sh lean/check.sh` to check the 5-, 8- and 16-level Walsh programs. The [7/3 FMA circuit](bridge/SHORT-PROOF.md) has a separate proof and cost model.
