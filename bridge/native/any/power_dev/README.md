# Power-of-two development runs

The production sources are `../power.hpp`, `../power.cpp`, and
`../verify_power.py`. The runs here are exploratory measurements used to
select the menu. Keep them separate from final validation or measurements
of the final planner.

## Candidate history

1. `initial.cpp` and `initial.csv` tried two to four Cooley–Tukey stages
   with separate and interleaved double-precision input/output.
   Longer split transforms were slow, especially at 16384 and 32768.
2. `new.cpp` and `expand.csv` tried two alternatives for longer lengths.
   Both process a wider input block and buffer output rows to enable
   contiguous stores. Suffix `f` moves the last stage's rotations to the
   preceding stage. Suffix `t` uses rotation-absorbing final codelets. For
   example, on split N=16384 the 8×16×16×8 shape took about 99 μs with
   direct stores, 46 μs with `f`, and 43 μs with `t`. Interleaved timings
   were about 48, 43, and 41 μs. These measurements combine the effect
   of input and output tiling. The larger direct-store penalty cannot
   be attributed solely to output stores without an additional ablation.
3. The production menu retains two options at N=32 and three at each
   other size. The old-family control uses the same tiling and outer CT
   schedule. It applies explicit rotations and Diamond codelets.
   A `p` after the first radix denotes a shared plain split-radix head,
   `b` and `d` mark Bridge and Diamond. Suffix `f` also applies the
   final rotations explicitly on the new path. This is an ablation
   of codelet families, not a historical whole-program benchmark.

`initial.csv` and `expand.csv` used local FFTW 3.3.11 MEASURE and nine
shuffled timing rounds of max(6, floor(577536 / N)) repeated transforms.
`final.csv` was a short numerical smoke test of the paired menu using
FFTW ESTIMATE, three rounds of max(6, floor(131072 / N)). Each error column
gives the worst relative L2 value over all tested plans for that N and layout.
Do not compare speeds across the two protocols. `screen.cpp` contains
the final smoke test, with FFTW reference and compensated direct sums for
all bins up to 512, then 16 stratified random bins. Impulse tests always use
a direct reference for all bins.

## Arithmetic

The new twiddled stage uses d = 8g and input j = a + 8b. To obtain
frequency u = p + gt after an earlier length l, multiply the b-input by
a phase bk/(gl), then take the g-point DFT at p. Apply the 8-point DFT
with absorbed phase a(k+lp)/(dl) at t. In turns, the exponent is

    b(k+lp)/(gl) + a(k+lp)/(dl) + at/8 = j(k+lu)/(dl) (mod 1).

Absorbed rotations use the existing scaled8 routine. For g=1, no inner
transform is needed. The combination uses standard Cooley–Tukey and
the pre-existing Bridge change of scale. This is an implementation
extension. There is no claim of a new asymptotic complexity.

Run `python3 -B ../verify_power.py` here to regenerate `counts.csv`.
This checks the mathematical constants of the generated codelets over
cyclotomic fields, the nonvanishing denominators and the CT phase expansion.
Its arithmetic counts include the explicit unity rotations in mode `f`.
One add/subtract, multiply, or FMA each costs one operation. FLOPs count
each FMA as two. SIMD lanes count separately. Data movement, permutations,
address calculations and signs folded into signed gates are outside
this arithmetic model.
