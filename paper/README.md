# Bridge and Reflect

[**A Complex FFT with Leading Coefficient 7/3 under Unit-Cost Fused Multiply-Add**](main.pdf)

gen740 · 14 pages · [LaTeX](main.tex) · [Table generator](main_tables.py)

| Pages | Sections | Contents |
|---|---|---|
| 1–2 | 1–2 | The cost model and the two savings in a split-radix merge |
| 3–6 | 3. Bridge | Complementary outputs, a 16-point example and the refined circuit |
| 7–8 | 4. Reflect | Paired real transforms, a [64-point example](../reflect/README.md#trace-the-64-point-graph) and the exact count |
| 9 | 5. Arbitrary lengths | Good–Thomas for both circuits, the mixed Bridge recurrence and Bluestein for large odd factors |
| 10 | 6. Formal verification | [Lean proof scope](../lean/fma/README.md) and assumptions |
| 11–12 | 7. Results | Gate counts, ordinary FLOPs, numerical checks and standalone kernels |
| 12–13 | 7.4–8. Reflect inside FFTW and discussion | Planner choices and execution times before and after the patch on Apple and Intel |
| 14 | Reproducibility | Verification commands, acknowledgments and references |

## Build the main paper

From the repository root, use Python 3.13+ and a recent TeX Live with pdfLaTeX, newtx, microtype, TikZ and the standard AMS packages. The generated files are included. To compile without regenerating tables, skip the Python step.

```sh
python3 -B paper/main_tables.py
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The generator checks the formulas against the saved counts and builds Table 5 from the benchmark archives. At 1,024 points, the [M3 Max comparison](../reflect/neon/README.md) times Reflect, Bridge, tiled kernels and four FFTW modes in matched rounds. Run the [benchmark](../reflect/neon/README.md#reproduce-the-comparison) to repeat it. The [earlier M3 Max results](../bridge/native/any/fixed_modes/summary.csv) supply the 65,536-point timings. The [paired NEON experiment](../bridge/native/batch/README.md) reports throughput for two simultaneous transforms.

### Reproduce Table 6

Table 6 compares stock and patched FFTW in the same planning mode. The table generator checks the [arm64](fftw/arm64.csv) and [x86-64](fftw/x86_64.csv) summaries, including the number of pairs, planner selections and control sizes. The [FFTW fork at the measured revision](https://github.com/gen740/fftw/tree/4dc458a606685f3fe9fa677357b1e0b3452f0161/dft/reflect) contains the source, compiler options, raw timings, plans, instruction counts and numerical checks. The test runs one out-of-place complex transform per call with interleaved doubles and one execution thread. Each process makes one plan per build, sign, size and mode. Its 20 pairs share that decision.

To reproduce the table from the archived raw data, run these commands from the root of this repository. Use the [native build instructions](https://github.com/gen740/fftw/tree/4dc458a606685f3fe9fa677357b1e0b3452f0161/dft/reflect#reproduce) for a new timing run.

~~~sh
git clone -b reflect https://github.com/gen740/fftw.git ../fftw
git -C ../fftw switch --detach 4dc458a606685f3fe9fa677357b1e0b3452f0161
for arch in arm64 x86_64; do
    python3 -B ../fftw/dft/reflect/summarize.py ../fftw/dft/reflect/results/$arch
    cmp ../fftw/dft/reflect/results/$arch/summary.csv paper/fftw/$arch.csv
done
python3 -B paper/main_tables.py
~~~

## Arbitrary lengths

For fixed odd $d$, both kernels retain the leading coefficient $7/3$ at lengths $d2^m$. With unrestricted $d$ the bound is $O(N\log N)$. The [convolution check](check_lengths.py) uses Bluestein for each odd factor above one. It compares Bridge and Reflect against direct summation on the same 72 seeded inputs, including the prime length 1,009. Bridge uses archived dyadic circuits through 65,536 points.

Table 2 uses radix-three and radix-five leaves. The [experiment](../bridge/appendix/experiment.py) checks each real basis input in floating point and every matrix entry in two prime fields. Run from the repository root with Python assertions enabled and clang++ with C++20 support.

```sh
python3 -B paper/check_lengths.py
python3 -B bridge/appendix/experiment.py --out paper/mixed.csv \
  --modes split deep pfa_old pfa_new pfa_reflect -- 40 1000 1536
python3 -B paper/main_tables.py
```

The last two commands regenerate [the mixed-length data](mixed.csv) and [the tables](main-data.tex). The [Reflect theorem](../lean/fma/Indexed.lean) covers powers of two. Section 5 gives a mathematical proof for arbitrary lengths. The separate [all-length Lean proof](../lean/README.md) concerns a different construction and cost model.

## Earlier drafts

| Construction | PDF | LaTeX | Gates at 1,024 points |
|---|---|---|---:|
| Reflect · Sharing rotations across paired real transforms | [4 pages](reflect.pdf) | [reflect.tex](reflect.tex) | 21,838 |
| Bridge · A complex FFT with leading coefficient 7/3 | [PDF](fft.pdf) | [fft.tex](fft.tex) | 22,240 |

[Elementary proof](construction.tex) · [Finite refinement](../bridge/PROOF.md) · [Base cases](../bridge/BASE-PROOF.md) · [Reflect proof guide](../lean/fma/README.md#reflect)

To rebuild the earlier drafts, run from this directory.

```sh
pdflatex -halt-on-error reflect.tex
pdflatex -halt-on-error reflect.tex
python3 -B tables.py
pdflatex -halt-on-error fft.tex
pdflatex -halt-on-error fft.tex
```

## Bridge benchmark data

The generated `figures-data.tex` is included so the paper can also be compiled on its own. `tables.py` reads the paired raw trials in `../bridge/native/any`. It recomputes the fastest FFTW mode per case, ratios, duplicate-plan variability, planning costs, load summaries and tables. See [reproduction commands](../bridge/native/any/REPRODUCE.md).

| Experiment | Initial 19 lengths | Odd-product follow-up |
|---|---|---|
| Earlier PATIENT-only runs | results | revision |
| Mac with fresh historical selections | four_modes | four_odd |
| Mac with saved plans | fixed_modes | fixed_odd |
| Linux with the same plans | x86_modes | x86_odd |

`avx_modes` records the first AVX2 follow-up. The separate `tuned` experiment compares fixed i9-9880H kernels at 1,024 and 65,536 points with the earlier plans in the same process. All four-mode runs compare execution after setup. A new measurement can produce different timings and winning FFTW modes.

The register lifetime study evaluates a [fixed register schedule](../bridge/native/any/x86_64/exact/scheduled/README.md) and two comparisons with the previous AVX2 schedule. The [strict build](../bridge/native/any/x86_64/exact/scheduled/strict/pooled.csv) links the assembly checked for the 22,240 arithmetic lanes. [Ordinary optimization](../bridge/native/any/x86_64/exact/scheduled/auto/pooled.csv) allows Clang to repack operations. Each comparison pools 135 rounds per layout from five processes. Run the checks below to recompute the tables from raw observations.

The [single-transform AVX2 experiment](../bridge/native/any/x86_64/exact/results/summary.csv) keeps the 22,240-gate circuit fixed. One worker on logical CPU 6 of the i9-9880H timed the original and AVX2 implementations, the separate 32 × 32 Flat kernel and all four FFTW modes in each layout. Each ratio is a median over three seeds and nine matched rounds per seed. The [raw measurements](../bridge/native/any/x86_64/exact/results/rows.csv) are separate from the earlier suites.

## Check the mathematics and evidence

The optional Lean checks use Lean 4.35.0 and its standard library. Their [scope](../lean/fma/README.md) distinguishes the recursive Fourier identities and abstract schedule counts from the emitted circuit checks below. From the repository root, with Python assertions enabled, run the following.

```sh
python3 -B lean/fma/check.py --reflect-audit
python3 -B bridge/proof_steps.py --bases
python3 -B bridge/check.py bridge/results/32.proof.gz bridge/results/1024.proof.gz
python3 -B bridge/direct.py 32 1024
python3 -B bridge/native/any/audit.py
python3 -B bridge/native/any/verify_plans.py | cmp - bridge/native/any/counts.csv
```

[Original circuit verification](../bridge/README.md) describes the exact matrix test, structural certificate, and reproduction at 65,536 points. [The native benchmark](../bridge/native/any/REPRODUCE.md) documents the compiler, supported platform, command lines, replay of saved plans, numerical tests and arithmetic counts of the timed plans. The full low-count circuit and the fast tiled plans have different arithmetic schedules.

The CSV files in [search/](search/) record the finite arithmetic comparisons and graph statistics. For the CPU schedules, verify the saved results and regenerate their operation counts as follows.

```sh
cd bridge/native/any
python3 -B audit.py tuned
python3 -B verify_avx.py avx_modes tuned
python3 -B verify_plans.py tuned | cmp - tuned_counts.csv
python3 -B verify_plans.py four_modes four_odd fixed_modes fixed_odd x86_modes x86_odd avx_modes | cmp - four_counts.csv
python3 -B stability.py fixed_modes x86_modes avx_modes tuned
python3 -B x86_64/exact/verify.py
python3 -B x86_64/exact/scheduled/check_saved.py
python3 -B x86_64/exact/audit.py x86_64/exact/results
```

The package reproduces the fixed rules and saved plan choices. The historical measurements document how the choices performed. Arithmetic identities refer to mathematical coefficients before rounding. Timing and error results concern compiled double-precision kernels.
