# Odd coprime transforms after the first benchmark

The 323-point result motivated this follow-up, so 323 was already visible during development. The two-factor Good–Thomas decomposition and the odd-radix sine and cosine pairing are standard. The measured change includes a different decomposition and memory layout. The codelet uses the classical odd-length identities directly.

Use `odd_modes(n)` and `odd(n,packed,mode)` from `odd.hpp`. As in the other native plans, allocate a plan per worker and preserve distinct buffers of 2n doubles. The arithmetic computes the unnormalized positive transform. Permutation, scratch access and output placement are inside the timed call. Both orders of each factorization are available.

## Arithmetic

Let N=AB with A,B coprime odd integers from 3 through 31. Write i for the inverse of A modulo B, and h for the inverse of B modulo A. Input and output indices, reduced modulo N, are

    J(s,j) = s A i + B j,        K(r,q) = r B h + A q.

The maps are bijections. Reduction modulo the two factors gives (B j,s) and (r,A q), respectively. Multiplying out gives

    J(s,j) K(r,q) = B j r + A s q   (mod AB).

Thus a length-A DFT over j at r followed by a length-B DFT over s at q is exactly the required transform. Stage one writes the result at r B+s. Stage two consumes that same location. Input and output permutations are fused into loads and stores.

For odd length D=2u+1 and j from 1 to u, let Eⱼ=xⱼ+x_{D−j} and Oⱼ=i(xⱼ−x_{D−j}), where i here is the imaginary unit. Compute DC as x₀+Σ Eⱼ. For 1≤k≤u,

    Cₖ = x₀ + Σ cos(2πjk/D) Eⱼ
    Sₖ =      Σ sin(2πjk/D) Oⱼ
    Yₖ = Cₖ+Sₖ,      Y_{D−k} = Cₖ−Sₖ.

This follows by combining exponential terms at opposite indices. Both input coordinates are independent and the two SIMD lanes hold the real and imaginary parts of one complex value. Signed operands and permutation implement multiplication by i. Input-independent coefficient generation is excluded.

One odd DFT uses 10u real additions or subtractions, 2u real multiplications to start the sine sums, and 4u²−2u real FMAs. The counts follow the source schedule even where composite lengths give trivial coefficients. Weight the costs by B for D=A and by A for D=B. At N=323, the totals are 3,050 additions, 610 multiplications, 9,762 FMAs, 13,422 operations and 23,184 conventional FLOPs.

## Checks and pilot

With assertions enabled, `python3 -B verify_odd.py > counts.csv` checks all radix coefficient exponents and both CRT maps using integer identities, with source guards. It does not verify compiler output or floating-point rounding. A prototype using s+Bj directly failed the impulse check at N=143. Replacing s with its CRT representative s A i restored the phase identity.

For the separate numerical test from this directory, set FFTW_INCLUDE and FFTW_LIBRARY to the installed directories. All lengths here have fewer than 1024 bins, so every bin also enters the comparison of FFTW with a compensated direct sum.

```sh
clang++ -std=c++23 -mcpu=native -O3 -ffp-contract=off -I"$FFTW_INCLUDE" -L"$FFTW_LIBRARY" \
  odd.cpp pilot.cpp -lfftw3 -framework Accelerate -o /tmp/odd-pilot
/tmp/odd-pilot
/tmp/odd-pilot 323 391 437 143 221
```

The no-argument test covered 182 ordered shapes, both layouts, one impulse and one random input for each layout, for 728 checks. The maximum relative L2 discrepancy against FFTW ESTIMATE was 3.9921e−16. FFTW versus direct was at most 3.24828e−16.

The exploratory file `quick.csv` contains N, layout, method and the median of nine shuffled rounds in nanoseconds. The FFTW baseline in that file uses MEASURE. Setup and the warmup call before each sample are outside the timed section. This screen uses one random input per case and serves only to identify candidate plans. The PATIENT benchmark and these exploratory data must be kept separate.
