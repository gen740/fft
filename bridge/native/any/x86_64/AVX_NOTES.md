# Fixed AVX2 plans for Intel Core i9-9880H

Use [avx1024.hpp](avx1024.hpp) and compile [avx1024.cpp](avx1024.cpp) on x86-64 Linux with AVX2 and FMA3. The fixed plans compute the positive-exponent, unnormalized DFT in natural order. Pass `true` for alternating real and imaginary parts or `false` for contiguous real and imaginary planes. Use disjoint input and output arrays of 2N doubles and one reusable plan per worker.

```cpp
#include "x86_64/avx1024.hpp"
#include <vector>
int main() {
    constexpr std::size_t n = 1024;
    std::vector<double> x(2*n), y(2*n);
    x[0] = 1;
    auto plan = abfft::any::tuned_x86(n, true);
    plan->run(x.data(), y.data());
}
```

From `bridge/native/any`, save the example as `example.cpp` and build it with Clang.

```sh
clang++ -std=c++23 -O3 -march=native -ffp-contract=off example.cpp x86_64/avx1024.cpp -o example
./example
```

The [tuned entry point](avx_tuned.hpp) supports only the two lengths below. The [benchmark guide](../REPRODUCE.md#four-lanes-on-x86-64) covers arbitrary lengths and the [count verifier](../verify_avx.py) checks phase and digit identities before rounding.

| N | Layout | Plan | Scalar operations | Ordinary FLOPs |
|---:|:---|:---|---:|---:|
| 1,024 | Split | `Flat/4/R8/S4/R8` | 31,744 | 39,936 |
| 1,024 | Interleaved | `Flat/8/S4/S4/R8` | 30,208 | 41,216 |
| 65,536 | Split | `Big4/16/S8/S4/S8/S4/S4` | 2,867,200 | 4,702,208 |
| 65,536 | Interleaved | `Big2/16/S8/S4/S8/S4/S4` | 2,867,200 | 4,702,208 |

**Flat** groups the four stages into a 32 × 32 transform. The first two stages transpose four inputs at a time and produce a 32 × 32 array. The final two fold the cross-dimension phase into their butterflies, keeping one row of 32 four-lane complex vectors live at a time.

**Big** groups the six stages into 512 × 128. A padded workspace carries the first three stages into the final three. The suffix 4 or 2 is the number of four-lane vectors processed together per row. Both layouts have the same mathematical stages.

## Full arithmetic circuit

The [single-transform 22,240-gate implementation](exact/README.md) keeps the certified circuit and packs independent operations into AVX2 lanes. Use its separate runner to compare the two lowerings, Flat and FFTW.

## Earlier four-lane control at N = 1024

`abfft::any::avx1024(packed)` returns the earlier fixed kernel labeled `AVX1024`. It stores 36 coefficient blocks. The two main stack buffers total 24 KiB and execution performs no heap allocation.

This is the same positive, unnormalized DFT as `Selected<0,4095>`.
For input index \(p+8q+64j\), let \(s,t,u\) be the respective output
digits from the transforms on \(j,q,p\). The output index is
\(s+16t+128u\). With \(W_n=\exp(2\pi i/n)\), the phase separates into

\[
 W_{16}^{js}\, W_{128}^{qs}\, W_8^{qt}\,
 W_{1024}^{p(s+16t)}\, W_8^{pu}.
\]

The 4×4 transposes change SIMD lanes from adjacent input digits \(p\)
to adjacent frequencies \(s\). Packed vectors use order 0,2,1,3 for both
twiddle generation and lane-local unpacking. Split vectors use natural order.
The two eight-point stages share the existing generated `factors8` and
`scaled8` from `../../tiled/kernels.hpp`. The branch at digit 4 handles
a possible cosine zero with an ordinary complex rotation. For the remaining
nonzero digits \(a\in\{1,2,3,5,6,7\}\), a zero would require
\(4ak/n\) odd where \(0\le k<n/8\). This is impossible for these powers
of two since \(a\) has at most one factor of two.

| Stage | Calls | Operations per call | Ordinary FLOPs per call |
|---|---:|---:|---:|
| Plain 16 | 64 | 160 | 168 |
| Scaled 8, middle | 128 | 63 | 119 |
| Scaled 8, last | 128 | 63 | 119 |
| Total | | 26,368 | 41,216 |

The control has the same scalar arithmetic cost as the two-lane fixed codelet.

## Reading stage labels

Read labels such as `AVX4/4/S4/S8/S8` from the innermost transform to the
outermost. The first radix is unrotated. R uses ordinary complex twiddles,
S folds the cosine factors into the merge. For a stage following a transform
of length \(L\), the input digit \(p\) receives phase \(W_{RL}^{pk}\)
at frequency \(0 \le k < L\) before the radix-\(R\) butterfly.
In the earlier `AVX4` schedules, a mixed-radix digit reversal is folded into the first transpose. Subsequent
stages execute in place until the last writes the requested output layout.

| Radix | Add/sub | Multiply | FMA | Operations | FLOPs |
|---|---:|---:|---:|---:|---:|
| 4 | 16 | 0 | 0 | 16 | 16 |
| 8 | 52 | 4 | 0 | 56 | 56 |
| 16 | 136 | 16 | 8 | 160 | 168 |
| R2 | 4 | 2 | 2 | 8 | 10 |
| R4 | 16 | 6 | 6 | 28 | 34 |
| R8 | 52 | 18 | 14 | 84 | 98 |
| S4 | 4 | 2 | 18 | 24 | 42 |
| S8 | 5 | 2 | 56 | 63 | 119 |

Multiply each row by \(N/R\) and sum over stages. The plain 16-point
butterfly has four radix-4 transforms at 16 additions each and four joins
at 16 additions each, plus four diagonal rotations at two additions each.
The 16 additions in each join include the sum and difference of the two
rotated odd branches.

In S4 the odd branches divide by \(d_p=\cos(2\pi pk/(4L))\).
Neither \(p=1\) nor \(p=3\) can give \(pk/L\) odd for \(0\le k<L\)
because \(L\) is a power of two. The ratio \(d_3/d_1=4d_1^2-3\) is
bounded throughout the stage. Digit 2 receives an ordinary complex rotation.
