# Reproducing fixed FFT benchmarks

Run these commands from `bridge/native/any`. Use Python 3.13+, a C++23 compiler (tested with Clang 21) and double-precision FFTW 3 with development headers. The supported hosts are Apple Silicon macOS with Accelerate and x86-64 Linux with AVX2 and FMA. Set `CXX`, `FFTW_INCLUDE` and `FFTW_LIBRARY` if needed. The last two variables name directories.

## Quick check

Use a fresh directory for each `--out`. Omitting it creates a temporary directory and prints its path.

```sh
work=$(mktemp -d)
python3 -B run.py 257 323 1024 --planner measure --out "$work/quick"
python3 -B audit.py "$work/quick"
cat "$work/quick/modes.csv"
python3 -B run.py --check 17 257 323 1000 1024 1536
```

The benchmark computes a positive-exponent, unnormalized, out-of-place complex DFT in double precision. It preserves the input and returns every bin in natural order. Both split and interleaved layouts run by default. The separate `--check` run exercises all available implementations in both layouts with random and impulse inputs. It checks all bins against FFTW and compares FFTW with a compensated direct sum on every bin through 1,024 points and 32 bins thereafter.

## CPU-specific plans

We tuned the fixed kernels for Apple M3 Max and Intel Core i9-9880H. The driver times the current plan (`selected`) and a reconstruction using the earlier Diamond kernels (`diamond`). Each uses code zero in its own plan list, with the two Intel overrides below. `--exact` adds the full 22,240-operation circuit at 1,024 points. This is a separate control.

On Apple Silicon, use the two-lane fixed plans directly. To repeat the original Apple experiment with all its controls, use the replay commands below.

```sh
python3 -B run.py --initial --exact --planner all 1024 65536 --out "$work/apple"
python3 -B audit.py "$work/apple"
```

### Four lanes on x86-64

On Linux, `--avx` runs [Flat and Big](x86_64/AVX_NOTES.md) at 1,024 and 65,536 points, respectively. At other lengths, the first available implementation can include a four-lane transform, including inside a convolution. `--control` adds the recorded two-lane plan as `narrow`. At 1,024 points `avx1024` also times the earlier 16 × 8 × 8 decomposition with four lanes.

```sh
python3 -B run.py --check --avx 1024 65536 --out "$work/verify"
taskset -c 6 python3 -B run.py --initial --avx --exact --control results/plans.csv \
  --planner all --seed 4381051 1024 65536 --out "$work/tuned"
python3 -B audit.py "$work/tuned"
python3 -B verify_avx.py "$work/tuned"
python3 -B verify_plans.py "$work/tuned" > "$work/tuned_counts.csv"
cmp "$work/tuned_counts.csv" tuned_counts.csv
python3 -B stability.py "$work/tuned"
```

The [fixed Intel run](tuned/modes.csv) uses the direct `tuned_x86` entry point. Repeat it with the command above. Its plan codes are names and cannot be supplied to `--replay`. The [basis test](checks/tuned/checks.txt) includes all 2,048 real and imaginary coordinate impulses for every wide 1,024-point implementation in each layout.

Change CPU 6 to an allowed logical processor as needed. The driver records Linux affinity in `build.json` and start/end CPU IDs in `cpu.csv`. For [one-second load samples](tuned_load.csv) on Linux with two logical CPUs per core, run `taskset -c 0 python3 -B x86_64/monitor.py 6 > "$work/load.csv"` in a second terminal during timing. Place the monitor on a separate physical core and stop it after the run. Clock frequency was uncontrolled.

### Single-transform 22,240-gate run

To compare two AVX2 schedules of the 22,240-gate circuit and count every arithmetic lane of the linked assembly, use the [strict benchmark](x86_64/exact/scheduled/README.md). It uses a single 1,024-point input.

```sh
python3 -B x86_64/exact/scheduled/check_saved.py
taskset -c 6 python3 -B x86_64/exact/scheduled/strict.py --runs 5 --out "$work/strict"
python3 -B x86_64/exact/scheduled/report.py "$work/strict"
```

The `--exact` control above retains the original two-lane lowering for historical replay. The separate [AVX2 comparison](x86_64/exact/README.md) runs both implementations of the same 22,240-gate circuit, the Flat control and all four FFTW modes.

```sh
python3 -B x86_64/exact/verify.py
taskset -c 6 python3 -B x86_64/exact/run.py --out "$work/exact"
python3 -B x86_64/exact/audit.py "$work/exact"
```

## Time archived plans

`--replay` loads the three numeric plan codes for `selected`, `dedicated` and `diamond` from an earlier experiment. It checks each label and creates fresh FFTW plans. Use the matching build options. `--initial` excludes the later coprime plans. Direct runs omit `dedicated` and their CSV files cannot serve as replay input.

These commands reproduce the choices used for the [Apple](fixed_modes/modes.csv) and [Intel](x86_modes/modes.csv) two-lane comparisons. On Linux, prefix timing commands with `taskset -c 6` as above. The 12 odd products were a separate follow-up motivated by the 323-point result.

```sh
python3 -B run.py --initial --suite --exact --replay results/plans.csv \
  --seed 1375493 --planner all --out "$work/fixed"
python3 -B run.py 143 221 247 299 323 391 437 493 551 667 713 899 \
  --replay revision/plans.csv --seed 1866463 --planner all --out "$work/odd"
python3 -B audit.py "$work/fixed" "$work/odd"
python3 -B stability.py "$work/fixed" "$work/odd"
python3 -B verify_plans.py "$work/fixed" "$work/odd" > "$work/counts.csv"
```

The [earlier AVX2 experiment](avx_modes/modes.csv) used different schedules. Its build metadata records the original invocation, including options retired from the current driver. Use the saved plan labels with `--replay`. Replay those choices separately on Linux.

```sh
taskset -c 6 python3 -B run.py --initial --avx --replay avx_modes/plans.csv \
  --control results/plans.csv --planner all --seed 2171759 \
  1024 64 128 256 512 257 509 2048 4096 --out "$work/avx"
python3 -B audit.py "$work/avx"
python3 -B verify_avx.py "$work/avx"
```

## Reading the results

`--planner all` clears FFTW wisdom before each of ESTIMATE, MEASURE, PATIENT and EXHAUSTIVE. Planning has no time cap and can take several minutes or longer. ESTIMATE supplies the numerical reference in this mode. Each length and layout uses the FFTW plan with the smallest median execution time over all 27 samples (three seeds, nine shuffled rounds each). This gives FFTW the benefit of selecting its mode on the evaluation data. The benchmark includes permutation, packing, convolution and output correction in execution time. Planning, setup and validation are separate.

In `modes.csv`, `fftw_over_method` is the median of the 27 **paired** ratios of that fixed FFTW winner's time to our time. Above one favors our plan. The historical column name `fftw_wins` counts rounds in which the reported method ran faster than the chosen FFTW plan. This can differ from dividing the displayed medians. `external_over_method` also considers available vDSP routines on macOS. See `summary.csv` for every method, `rows.csv` for raw samples and `plans.csv` for labels and setup. Current runs keep the archive schema with an empty `history.csv` apart from the header. Historical metadata and timings describe the builds in use at the time. [stability.py](stability.py) reports relative median absolute deviation and compares duplicate plans where available. [verify_plans.py](verify_plans.py) checks ideal scalar formulas separately from the native floating-point tests.
