# Earlier FFT constructions (5/2 complex, 5/4 real)

A candidate improvement to the constructive arithmetic upper bound for the discrete Fourier transform (DFT), when a scalar fused multiply-add (FMA), multiplication, addition or subtraction costs one operation. This metric is sometimes called a *flap*, as distinct from a FLOP.

For a power-of-two length N, the leading arithmetic cost of the construction is

| Transform | Linzer–Feig (1993) | This construction | Leading-term reduction |
|---|---:|---:|---:|
| Complex → complex | (8/3) N log₂ N | (5/2) N log₂ N | 6.25% |
| Real → nonredundant complex | (4/3) N log₂ N | (5/4) N log₂ N | 6.25% |

The leading coefficient of 5/2 can already be derived by combining the known Alman–Rao decomposition with Sussman’s October 2026 Walsh construction. The candidate novelty is the additional finite-size savings from overlapping transform boundaries; see the [prior-art audit](NOVELTY.md). Lower-order terms matter. For **N = 1024** the exact count drops from **25,488 to 23,120** (9.29%) for complex data and **11,722 to 10,826** (7.64%) for real data.

This is a research prototype and a candidate improvement over the cited arithmetic bounds, **not** a proof of globally minimal operation count or a claim of faster runtime than FFTW. Independent mathematical review is welcome. The construction uses precomputed constants; output is unnormalized and in natural order, with positive DFT exponent. Negative exponent follows by conjugation; the mathematical count absorbs sign choices rather than charging a separate machine instruction for each.

## Exact arithmetic counts

Let m = log₂ N ≥ 3. The costs derived in [MATHEMATICS.md](MATHEMATICS.md) are

$$C_m=\frac{10m-9}{4}N+6-\frac{N/2+(-1)^m-3}{3}-2\max(0,m-4)$$

$$T_m=\frac{15m-23}{12}N+\frac{27+(-1)^m}{6}-\max(0,3m-14).$$

For N=2,4 the complex costs are 4,16 and the real costs 2,6. The prior comparable bounds are from [Linzer and Feig, *Mathematics of Computation* 60 (1993), 347–361](https://doi.org/10.1090/S0025-5718-1993-1159169-0):

$$L_m=(8m/3-16/9)N+2-\frac{2}{9}(-1)^m,\qquad L_m^{\mathrm{real}}=L_m/2-N+2.$$

| N | Prior complex | New complex | Prior real | New real |
|---:|---:|---:|---:|---:|
| 8 | 52 | 48 | 20 | 19 |
| 64 | 912 | 808 | 394 | 358 |
| 1,024 | 25,488 | 23,120 | 11,722 | 10,826 |
| 16,384 | 582,544 | 533,832 | 274,890 | 255,294 |
| 32,768 | 1,252,468 | 1,149,596 | 593,468 | 551,568 |
| 65,536 | 2,679,696 | 2,463,044 | 1,274,314 | 1,185,080 |

The key construction combines adjacent butterfly pairs, reducing eight scalar operations to seven, and reuses partial outputs of small Walsh transforms. Special-angle rotations can also be merged. The [derivation](MATHEMATICS.md) explains the identities, recursive structure, compatibility and count. [Detailed proof notes](PROOF-DETAILS.md) contain the all-length case analysis (Japanese).

## Native 1024-point optimized implementation

A separate tiled NEON implementation using the mathematically verified short FFT codelets now attains **1.235 µs versus FFTW PATIENT's 1.422 µs** on the Apple M3 Max (paired 1.152×, 63/63 wins on fresh seeds). An all-new-codelet version is also faster than FFTW (1.327 µs, paired 1.066×). The fastest native composition does not preserve the global 23,120-operation count. See the [native implementation, controls and reproduction instructions](native/README.md).

## 1024-point benchmark

### Exact circuit count and error

| Transform | Add/sub | Nonunit FMA | Total flaps | Max relative L2 error¹ |
|---|---:|---:|---:|---:|
| Complex | 4,062 | 19,058 | 23,120 | 3.30e−16 |
| Real | 1,636 | 9,190 | 10,826 | 3.06e−16 |

¹ Four deterministic test inputs per size and transform (impulse, alternating sequence, two random inputs); compared with direct summation using separate accurate summation of the real and imaginary terms via Python's math.fsum. These are observed errors, not a uniform error bound. See [raw numerical checks](results/numerical.csv).

Counting FMA as two FLOPs instead, these particular circuits perform 42,178 and 20,016 FLOPs respectively. The optimization claim is specifically about the one-operation FMA model.

### Original direct-lowering CPU runtime (complex double precision, 1024 points)

Fresh measurement on Apple Silicon (M3 Max), macOS 27.3, Apple clang 21.0.0, FFTW 3.3.11 PATIENT. Out-of-place, split real/imaginary layout, positive-exponent full transform; all methods exclude setup/planning. One thread, 3 seeds × 17 randomized-order rounds, median per transform. The generated kernel uses explicit scalar FMA or two-lane NEON FMA, and the same exact operation stream as the proof.

| Method | One transform (µs) | Two independent transforms, per transform (µs) |
|---|---:|---:|
| FFTW PATIENT | 1.410 | 2.435 |
| Apple Accelerate vDSP | 1.709 | 3.422 |
| Earlier FMA construction (23,994 operations) | 12.924 | 6.881 |
| **New construction (23,120 operations)** | **11.650** | **6.752** |

The new circuit is about 1.11× faster than the earlier generated scalar circuit, but **8.26× slower than FFTW** for one transform. This is a deliberately straightforward lowering of a long straight-line program. The assembly contains many spills/reloads; the arithmetic-count reduction does not by itself translate to optimized CPU speed. The implementation of real-input runtime is not benchmarked here. Timing of actual FFTs includes memory and instruction scheduling; the arithmetic count does not.

[Summary CSV](results/diamond_cpu.csv) · [Individual timing rows](results/diamond_cpu_rows.csv.xz) · [Assembly counts](results/diamond_asm.csv)

## Reproduce

Python 3.13+ (numerical replay uses math.fma); operation generation and exact verification use only the standard library. Do not run with Python's -O flag, which disables assertions.

```sh
# Count and verify the full 1024-point circuits.
python3 -B -S verify_diamond.py --rot --tree 10
python3 -B -S verify_diamond.py --real --tree 10

# Reproduce all power-of-two sizes from 2 through 65536.
python3 -B -S verify_diamond.py --rot --tree {1..16}
python3 -B -S verify_diamond.py --real --tree {1..16}

# Export a proof and check it independently.
python3 -B -S diamond_emit.py --rot --tree 10 --proof > complex.proof
python3 -B -S verify_diamond.py --file complex.proof

# Export executable straight-line arithmetic (without proof metadata).
python3 -B -S diamond_emit.py --rot --tree 10 --slp > complex.slp

# Numeric verification and rejection tests.
python3 -B -S check_diamond_numeric.py
python3 -B -S test_diamond.py
```

The symbolic verifier derives the reference DFT recursion separately and verifies the rewrite as exact algebraic equalities, including the coefficient count, output order and scale. Saved outputs are [complex proofs](results/complex-proof.csv) and [real proofs](results/real-proof.csv). The all-length recurrence is explained in the mathematical note; the finite checks are not a replacement for this argument.

On Apple Silicon, with clang++ and FFTW 3.3.11 installed:

```sh
# Set these if FFTW isn't located in the Nix store:
# export FFTW_INCLUDE=/directory/containing/fftw3.h
# export FFTW_LIBRARY=/directory/containing/libfftw3.dylib
python3 -B -S benchmark.py benchmark-output 10
```

The generator, verifier and benchmark are self-contained; there is no dependency on any search engine or private repository. The original experiment was AI-assisted. This repository is intended to isolate the mathematical result and reproducibility.

## Related work

- [Linzer & Feig (1993), Modified FFTs for fused multiply-add architectures](https://doi.org/10.1090/S0025-5718-1993-1159169-0) — comparison bound.
- [Alman & Rao (2023), Faster Walsh-Hadamard and Discrete Fourier Transforms](https://arxiv.org/abs/2211.06459) — decomposition combining Walsh and Fourier transforms.
- [Sussman, Walsh-Hadamard operation-count constructions](https://github.com/jacobalansussman/wht-fewer-operations) — partial-output Walsh techniques.
- [Bergach (2026)](https://arxiv.org/abs/2604.00567) — selecting the larger sine/cosine factor for stable rotations.
- [Caprioli (2025), On the Flop and Flap Counts of the 2,8-Split-Radix FFT](https://arith2025.org/proceedings/215900a045.pdf) — motivation and comparable arithmetic metric, citing the Linzer–Feig bound.

The priority of the finite-size upper bound relative to all prior research remains under review; sub-N-log-N asymptotic exact-arithmetic algorithms are known. See [NOVELTY.md](NOVELTY.md) for the stronger derived baseline and limitations. This is a standalone experimental repository, not yet a production FFT library.
