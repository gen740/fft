# FFT papers

| Paper | PDF | LaTeX | 1,024 complex points |
|---|---|---|---:|
| Reflect · Sharing rotations across paired real transforms | [4 pages](reflect.pdf) | [reflect.tex](reflect.tex) | 21,838 gates |
| Bridge · A complex FFT with leading coefficient 7/3 | [7 pages](fft.pdf) | [fft.tex](fft.tex) | 22,240 gates |

## Reflect

The [64-point example](../reflect/README.md#trace-the-64-point-graph) traces one five-FMA block. The [Lean proof](../lean/fma/AllPowers.lean) constructs one circuit for every power of two. It proves both the Fourier outputs and the cost, including the linear term. The [proof guide](../lean/fma/README.md#reflect) describes the scalar and root assumptions. The Python scheduler and its emitted programs have separate finite checks.

## Bridge

[Elementary proof](construction.tex) · [Finite refinement](../bridge/PROOF.md) · [Base cases](../bridge/BASE-PROOF.md) · [Lean checks](../lean/fma/README.md) · [Measurement protocol](../bridge/native/any/REPRODUCE.md)

Section 2 proves the 7/3 bound. Follow the 16-point example from the retained wires in Figure 1 through the five-gate rotation in Figure 2 to the four output bins. Section 3 summarizes counts, verification and timings.

This is a research draft by gen740 and Astra. No claim of priority, optimality, universal CPU superiority or an unrestricted complexity record is intended. The initial 19-length experiment and the exploratory revision for odd products use separate data. No external submission has been made.

## Build both papers

Use Python 3.13+ and a recent TeX Live with pdfLaTeX, newtx, microtype, TikZ and the standard AMS packages. Run from this directory.

```sh
pdflatex -halt-on-error reflect.tex
pdflatex -halt-on-error reflect.tex

# Bridge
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
python3 lean/fma/check.py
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
