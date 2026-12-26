# Crossed-rotation FFT: 7/3 N log₂ N + O(N)

This directory reproduces the fixed arithmetic construction independently of any search or training library. It contains a generator, an exact structural verifier, a second Fourier-matrix verifier, and archived circuits and results.

For a first read, see the [short proof](SHORT-PROOF.md). It gives an elementary construction with the same leading coefficient and then explains the extra two savings at each large merge. The [full proof](PROOF.md) follows the particular orientations used by the generator.

```sh
python3 -B demo.py 1024
python3 -B proof_steps.py --bases
```

## Mathematical model and derivation

Let $N=2^m$, and define the unnormalized transform by $X_k=\sum_j x_j e^{2\pi i jk/N}$. Complex inputs are pairs of independent real scalars. The cost unit is a scalar signed addition/subtraction, multiplication or fused multiply-add (FMA), with input-independent constants precomputed; no output scaling is omitted. Signed operands are permitted. This model does not count loads, stores, standalone machine negations, or SIMD instructions.

For $n=4r$, split into sub-DFTs $A=F_{2r}(x_{2l})$, $D=F_r(x_{4l+1})$, and $G=F_r(x_{4l-1})$. Put $B=D+G$, $C=D-G$, and $Z=iC$. With $\alpha=\cos(2\pi k/n)$ and $\beta=\sin(2\pi k/n)$,

$$X_k,X_{k+2r}=A_k\pm(\alpha B+\beta Z),$$
$$X_{k+r},X_{k+3r}=A_{k+r}\pm(-\beta B+\alpha Z).$$

This late-Walsh conjugate-pair decomposition is known (Alman–Rao, Algorithm 2). The proposed construction crosses the real and imaginary lanes of the two general-angle rotations, so both have the same input ordering and reduced coefficient $t=\min(\alpha,\beta)/\max(\alpha,\beta)$. Adjacent butterfly pairs can then share a temporary value, saving one scalar operation for each compatible four-cell diamond. The original two-stage identity is explained in [the earlier derivation](BASE-CASES.md). In the new arrangement, both sides of the intermediate Walsh stage participate. If a primary rotation output is $p=\eta x+ty$ and its secondary is $s=y-\eta tx$, the latter can be represented via either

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
python3 -B check.py results/32.proof.gz results/1024.proof.gz
work=$(mktemp -d)
python3 -B run.py --out "$work" > "$work/counts.csv"
cmp "$work/counts.csv" results/counts.csv
# Length 65,536 proof and circuit are regenerated in $work, not stored twice.
python3 -B check.py "$work/65536.proof.gz"
python3 -B matrix.py 1 2 3 4 5 6 7 8
# Independent exact modular Fourier-matrix check; requires a C++ compiler. Set CXX to override clang++.
python3 -B direct.py 32 1024
```

The default demo uses a temporary file. For 1,024 points and below it compares every bin with a direct sum. At larger sizes it samples 34 bins and still verifies the full circuit structurally. A plain-text 65,536-point proof is about 162 MB.

The structural verifier compares local expressions exactly and independently reconstructs the DFT decomposition. The matrix verifier uses a cyclotomic ring and does not rely on the recursive FFT specification. The 1,024-point modular check evaluates all roots in two prime fields and proves coefficient equality using an explicit integer numerator bound smaller than their product, rather than treating random fingerprints as proof. See [direct.csv](results/direct.csv). [counts.csv](results/counts.csv) includes the SHA-256 of each generated straight-line program.

## Numerical stability

For the exact-count 65,536-point circuit, the maximum observed relative L2 error versus vDSP was 9.55e-15. A guarded version disabling small-angle fusions uses 2,353,406 operations and gives 6.40e-16 on these test inputs. These are observed errors, not worst-case bounds. [Raw numerical checks](results/accuracy.csv) and [guarded checks](results/guarded_error.csv). Native tiled performance and verification are documented [separately](native/README.md).

On macOS, reproduce the accuracy tables in a fresh directory. Both scripts regenerate the omitted 65,536-point program when needed and compare its digest with the archive. Pass `--sizes 1024` for a smaller run, or `--circuits "$work"` if you already generated both compressed programs with `run.py --out`.

```sh
dest=$(mktemp -d)
python3 -B replay.py --out "$dest"
python3 -B guard_large.py --out "$dest"
```

## Fixed schedules

The generator implements the [fixed rules](rules.py). In the separate [tiled FFT1024 benchmark](native/README.md), both methods evaluated 84 first-stage rotation masks and selected mask 4095. This tie gives no evidence of a selection advantage. The [timing experiments](native/any/REPRODUCE.md) compare the resulting implementations.

## Prior art

[Prior literature](PRIOR-ART.md) distinguishes the known conjugate-pair decomposition, Walsh identities and diagonal scaling from the proposed recursively compatible general-angle fusion. Priority and optimality are not established.
