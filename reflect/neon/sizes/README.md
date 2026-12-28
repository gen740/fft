# Reflect NEON from 32 to 8,192 points

On this Apple M3 Max, the fully unrolled Reflect circuit beat FFTW for interleaved complex transforms from **32 through 1,024 points**. It lost for **2,048 through 8,192 points**. Split data favored the tiled implementation throughout.

![Paired time ratios for interleaved and split layouts](speed.svg)

Each row covers one unnormalized, positive-exponent complex transform in double precision. Times are medians in nanoseconds. We select the FFTW mode with the lowest median for each size and layout. Ratios are the median of FFTW time divided by Reflect time within each matched round. Values above one favor Reflect. Wins count rounds where Reflect took less time than the selected FFTW mode.

## Interleaved

| N | Reflect gates | Reflect (ns) | Bridge (ns) | Tiled (ns) | FFTW (ns) | FFTW / Reflect | Wins |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 316 | 18.5 | 55.8 | 25.4 | 24.0 | 1.301× | 63/63 |
| 64 | 774 | 47.2 | 133.7 | 60.4 | 61.1 | 1.330× | 60/63 |
| 128 | 1,840 | 102.3 | 264.2 | 126.9 | 123.5 | 1.217× | 63/63 |
| 256 | 4,270 | 241.2 | 528.1 | 308.4 | 284.4 | 1.179× | 61/63 |
| 512 | 9,728 | 588.9 | 1,152.9 | 674.3 | 700.0 | 1.174× | 56/63 |
| 1,024 | 21,838 | 1,270.3 | 2,231.7 | 1,323.8 | 1,437.8 | 1.132× | 60/63 |
| 2,048 | 48,448 | 12,279.7 | 9,719.3 | 3,251.8 | 3,347.9 | 0.275× | 0/63 |
| 4,096 | 106,446 | 28,280.7 | 23,962.1 | 7,254.5 | 7,880.2 | 0.283× | 0/63 |
| 8,192 | 232,000 | 62,127.9 | 73,016.6 | 18,148.6 | 20,302.1 | 0.326× | 0/63 |

## Split

| N | Reflect gates | Reflect (ns) | Bridge (ns) | Tiled (ns) | FFTW (ns) | FFTW / Reflect | Wins |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 316 | 28.0 | 43.0 | 20.5 | 26.8 | 0.952× | 6/63 |
| 64 | 774 | 64.4 | 107.2 | 48.4 | 63.1 | 0.925× | 10/63 |
| 128 | 1,840 | 135.1 | 214.4 | 107.5 | 124.1 | 0.922× | 10/63 |
| 256 | 4,270 | 334.4 | 447.4 | 291.4 | 321.7 | 0.973× | 27/63 |
| 512 | 9,728 | 740.4 | 910.6 | 557.2 | 693.1 | 0.944× | 9/63 |
| 1,024 | 21,838 | 1,605.0 | 1,751.9 | 1,156.9 | 1,417.8 | 0.887× | 1/63 |
| 2,048 | 48,448 | 13,816.0 | 7,809.3 | 3,149.3 | 3,290.4 | 0.241× | 0/63 |
| 4,096 | 106,446 | 31,416.5 | 21,215.3 | 7,288.7 | 8,304.6 | 0.266× | 0/63 |
| 8,192 | 232,000 | 93,706.4 | 72,191.7 | 18,789.2 | 23,860.7 | 0.265× | 0/63 |

[Summary and FFTW modes](results/summary.csv) · [Raw measurements](results/rows.csv) · [Planning times](results/plans.csv) · [Compiled instruction counts](results/instructions.csv) · [Numerical checks](results/checks.csv)

The [first sweep](results/first/summary.csv) is archived separately. It used the same seeds and the same interleaved assembly. In split kernels through 512 points it used x7 instead of x6 for the imaginary output base. All other assembly lines matched after accounting for this register rename. The tables above use a fresh build from the included generator.

## Why the drop at 2,048 points?

The generated kernel contains no loop. Each gate pair has its own instruction. The interleaved code grows from 29,223 instructions (114.2 KiB) at 1,024 points to 65,316 (255.1 KiB) at 2,048. The performance cores on this machine report a 192 KiB L1 instruction cache through `sysctl hw.perflevel0.l1icachesize`.

A [separate control](footprint.py) calls identical copies of the 512-point interleaved kernel in rotation. It keeps the input, output, scratch, coefficient table, arithmetic and number of calls fixed. Each copy adds 12,895 instructions, or 50.4 KiB. We randomize the number of copies tested in each of 21 rounds, warm up with 180 calls and time 3,600 calls per sample.

| Distinct copies | Code (KiB) | Median ns per FFT |
|---:|---:|---:|
| 1 | 50.4 | 553.4 |
| 2 | 100.7 | 548.4 |
| 3 | 151.1 | 557.2 |
| 4 | 201.5 | 1,165.4 |
| 5 | 251.9 | 2,290.6 |
| 6 | 302.2 | 2,304.6 |

The [control timings](results/footprint.csv) rise sharply between three and four copies. Instruction footprint is a plausible contributor. This experiment also changes instruction addresses and branch targets. We did not measure cache misses or isolate data traffic in the large transforms.

## Protocol

- [Host and compiler](../results/environment.txt) match the earlier 1,024-point experiment. This sweep uses independent plans and a different method set. Other applications were active during the sweep. Absolute times varied between processes. Small margins should be treated as inconclusive.
- For each size and layout, three processes use different seeds. Each creates ESTIMATE, MEASURE, PATIENT and EXHAUSTIVE plans with input preservation and clears wisdom before each plan. After one discarded round each process runs 21 rounds with the same input and addresses for all seven methods, in random order. Each sample measures 2,097,152 / N calls after 128 warmups. Setup and error checks are outside the timer. The last win-count field in the CSV also checks how often the paired median favors Reflect when reselecting the best FFTW mode within each process.
- Reflect uses the checked `short` circuit and the same register allocation policy at every size. The generator checks the circuit hash against [reference.csv](../../reference.csv), replays each signed lane and checks all output wires. The executable audit checks the arithmetic mix. For both layouts at each size all 2N basis inputs and 32 random inputs agreed with scalar replay under floating-point equality. The largest relative L2 difference from FFTW ESTIMATE in those checks was 3.87e-15.
- Bridge uses [the full circuit](../../../bridge/native/lower.py) with the existing 1,024-point header and signature-based SIMD grouping (mode 2) at other sizes. Interleaved Bridge includes conversion to and from split arrays. The [tiled kernel](../../../bridge/native/any/power.cpp) uses [previously selected plans](../../../bridge/native/any/fixed_modes/plans.csv), with power mode 0 at 1,024 points. It uses a different arithmetic schedule. Bridge grouping and Reflect allocation have different tuning histories.

## Reproduction

From the repository root on Apple arm64, use Python 3.13+, Apple Clang, `otool` and double-precision FFTW. Set the two FFTW directories explicitly if pkg-config is unavailable.

```sh
export FFTW_INCLUDE="$(pkg-config --variable=includedir fftw3)"
export FFTW_LIBRARY="$(pkg-config --variable=libdir fftw3)"
work=$(mktemp -d)
sh reflect/neon/sizes/run.sh "$work/sweep"
manifest="$PWD/reflect/neon/sizes/results/assembly.sha256"
(cd "$work/sweep" && shasum -a 256 -c "$manifest")
python3 -B reflect/neon/sizes/plot.py "$work/sweep/results" > "$work/speed.svg"
```

To generate just one size, run `python3 -B reflect/neon/generate.py --size 512 > reflect512.s`. The exported C symbols are `reflect512` and `reflect512_split`. Each takes a const double input pointer, a double output pointer and a double scratch pointer. Use disjoint buffers of 2N, 2N and 4N doubles respectively. Split stores the imaginary plane immediately after the real plane. Substitute any supported size for 512.
