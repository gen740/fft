# Native FFT: measurement and verification

ARM64 C++20, complex double, positive exponent, natural order, unnormalized, separate input/output arrays. [fft.hpp](fft.hpp) exposes reusable `abfft::FFT1024` and `abfft::FFT65536` plans. The 65,536-point plan contains scratch space and should be allocated once per worker.

## Measured performance

Apple M3 Max, macOS 27.3, Apple clang 21, FFTW 3.3.11 PATIENT | PRESERVE_INPUT, Accelerate vDSP, one measurement thread. Three holdout seeds with shuffled paired rounds; setup excluded.

| N | This FFT (µs) | FFTW (µs) | vDSP (µs) |
|---:|---:|---:|---:|
| 1,024 | 1.486 | 1.825 | 2.245 |
| 65,536 | 286.949 | 384.977 | 780.936 |

Paired median speedups: 1.222× and 1.353× vs FFTW, 63/63 and 51/51 wins. The tiled 65,536 plan uses 2,920,448 operations. The exact 22,240-operation kernel runs in 2.329 µs at 1,024. The fixed configurations are the same ones selected by the specialized control.

- 1,024: [raw](final/rows.csv), [summary](final/summary.csv), [configuration hashes](final/frozen.sha256).
- 65,536: [raw](large/next/holdout.csv), [summary](large/next/results.csv), [counts](large/counts.csv).
- Two independent transforms in interleaved-lane layout: [batch](batch/README.md).

## Verify and reproduce

```sh
sh try.sh
python3 -B verify_exact.py
cd tiled
python3 -B generate.py | cmp - kernels.hpp
python3 -B verify.py
python3 -B verify_stages.py
python3 -B reject.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off demo.cpp -o /tmp/fft-demo
/tmp/fft-demo
cd ../batch
python3 -B run_batch.py --check-only
cd ../large
python3 -B verify.py
clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off next/example.cpp -o /tmp/fft-large
/tmp/fft-large
```

Reproduce the actual 1,024 benchmark: `python3 -B build.py /tmp/fft-bench` from this directory. For 65,536 run `python3 -B large/next/test.py` (overwrites archived CSVs). Requires FFTW headers/library, Apple Accelerate; set FFTW_INCLUDE and FFTW_LIBRARY if not using Nix. Reproducing the mathematical circuit itself does not need FFTW.
