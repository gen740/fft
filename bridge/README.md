# Crossed-rotation FFT: 7/3 N log₂ N + O(N)

This directory reproduces the fixed arithmetic construction independently of any search or training library. It contains a generator, an exact structural verifier, a second Fourier-matrix verifier, and archived circuits and results.

## Mathematical model and derivation

Let $N=2^m$, and define the unnormalized transform by $X_k=\sum_j x_j e^{2\pi i jk/N}$. Complex inputs are pairs of independent real scalars. The cost unit is a scalar signed addition/subtraction, multiplication or fused multiply-add (FMA), with input-independent constants precomputed; no output scaling is omitted. Signed operands are permitted. This model does not count loads, stores, standalone machine negations, or SIMD instructions.

For $n=4r$, split into sub-DFTs $A=F_{2r}(x_{2l})$, $D=F_r(x_{4l+1})$, and $G=F_r(x_{4l-1})$. Put $B=D+G$, $C=D-G$, and $Z=iC$. With $\alpha=\cos(2\pi k/n)$ and $\beta=\sin(2\pi k/n)$,

$$X_k,X_{k+2r}=A_k\pm(\alpha B+\beta Z),$$
$$X_{k+r},X_{k+3r}=A_{k+r}\pm(-\beta B+\alpha Z).$$

This late-Walsh conjugate-pair decomposition is known (Alman–Rao, Algorithm 2). The proposed construction crosses the real and imaginary lanes of the two general-angle rotations, so both have the same input ordering and reduced coefficient $t=\min(\alpha,\beta)/\max(\alpha,\beta)$. Adjacent butterfly pairs can then share a temporary value, saving one scalar operation for each compatible four-cell diamond. The original two-stage identity is explained in [the earlier derivation](../MATHEMATICS.md). In the new arrangement, both sides of the intermediate Walsh stage participate. If a primary rotation output is $p=\eta x+ty$ and its secondary is $s=y-\eta tx$, the latter can be represented via either

$$ts=p-\eta(1+t^2)x,\qquad s/t=-p+(t+1/t)y.$$

The surviving scalar and scale determine which form to use, and subsequent coefficients absorb the scale. The output is still the full unscaled DFT. The [six-bit local orientation rule](rules.py) and [proof notes](PROOF.md) describe how the choices are consistent across recursive boundaries, including exceptional angles and the 16- and 32-point base constructions.

For each recursion node of size $n\ge64$, the reference merge takes $4n-4$ scalar operations. It admits $r$ child-to-Walsh fusions, $r-1$ Walsh-to-rotation fusions and two special-angle fusions, saving $2r+1=n/2+1$. The net merge is $7n/2-5$. Thus $T_m=T_{m-1}+2T_{m-2}+7N/2-5$. Substitution of the form $T_m=(am+b)N+d+e(-1)^m$ yields $3a/2=7/2$; the base cases $127,323$ give

$$T_m=(7m/3-233/144)N+5/2+(19/18)(-1)^m.$$

Counting a nonunit FMA as two FLOPs instead gives $(9m/2-275/48)N+9/2+(-1)^m/6$. This is **not** a new conventional FLOP record.

## Reproduce the exact counts and proofs

Python 3.13+; no optimizer library or external Python dependency is required. Keep assertions enabled. Run the commands from this directory:

```sh
python3 -B run.py --slp 10 > /tmp/fft1024.slp
shasum -a 256 /tmp/fft1024.slp
python3 -B check.py results/32.proof.gz results/1024.proof.gz results/65536.proof.gz
work=$(mktemp -d)
python3 -B run.py --out "$work" > "$work/counts.csv"
cmp "$work/counts.csv" results/counts.csv
python3 -B matrix.py 1 2 3 4 5 6 7 8
# Independent exact modular Fourier-matrix check; requires clang++.
python3 -B direct.py 32 1024
```

The structural verifier compares local expressions exactly and independently reconstructs the DFT decomposition. The matrix verifier uses a cyclotomic ring and does not rely on the recursive FFT specification. The 1,024-point modular check evaluates all roots in two prime fields and proves coefficient equality using an explicit integer numerator bound smaller than their product, rather than treating random fingerprints as proof. See [direct.csv](results/direct.csv). [counts.csv](results/counts.csv) includes the SHA-256 of each generated straight-line program.

## Numerical and CPU evaluation

The direct codegen benchmark on an Apple M3 Max (double precision, complex 1024, one transform, 51 rounds) measured:

| Method | Median time (µs) |
|---|---:|
| FFTW PATIENT | 1.406 |
| vDSP | 1.706 |
| Old 5/2 global circuit | 11.589 |
| New 7/3 global circuit | 11.850 |

These are not tuned native library results. The count improvement alone did not speed up this direct lowering. In numerical replay, relative L2 error versus vDSP was up to 9.55e-15 at length 65,536 on the test inputs; disabling certain small-angle fusions reduced this to 6.40e-16 with 2,353,406 operations. These are observed errors, not worst-case bounds.

[Native timing](results/native.csv), [raw rounds](results/native_rows.csv), [numerical comparison](results/accuracy.csv), [guarded counts](results/guarded.csv), [guarded errors](results/guarded_error.csv). On Apple Silicon, the native benchmarking and error experiments can be rerun with `python3 -B bench_native.py`, `python3 -B replay.py`, and `python3 -B guard_large.py` (FFTW headers/library and Accelerate are required). The results files are overwritten on rerun.

## Scope and attribution

The contribution under investigation is the general-angle, recursively compatible fusion and its exact arithmetic count, not the known conjugate-pair decomposition or the individual butterfly identities. [Prior literature](rotation/prior.md) includes Linzer–Feig, Johnson–Frigo, Alman–Rao, Voronenko–Püschel and Sussman's Walsh construction. No identical 7/3 construction was found in the searches to date, but priority and optimality are not established. This construction was developed using AI-assisted experiments with a general optimization project and specialized search. The fixed schedule is fully reproducible without that project; it is not evidence that the general optimizer is necessary. Independent review of the all-length argument is welcome.
