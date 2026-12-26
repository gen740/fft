# A Lean proof for the exact DFT at every positive length

For the power-of-two FFT, see the [Lean proofs for the 7/3 coefficient](fma/README.md).

[AllLengths.lean](AllLengths.lean) proves that a fixed pair of programs computes the exact DFT for every positive length in the Big O Speedrun abstract machine. It also bounds their combined work, including order selection and one root query. We check three versions of the Walsh algorithm separately, with **5, 8 and 16 levels**.

This proof concerns a different algorithm and cost model from the [power-of-two FMA circuit](../bridge/SHORT-PROOF.md). It does **not** establish the 7/3 coefficient, the 22,240-operation count or the behavior of the C++ kernels.

## Run the proof

Use Lean 4.35.0, Python 3, a POSIX shell and curl. With Elan installed, run these commands from the repository root.

```sh
elan toolchain install leanprover/lean4:v4.35.0
sh lean/check.sh
```

If Lean 4.35.0 is already on your PATH, just run the second command. No Mathlib or Python packages are required. The driver prints the temporary build directory and keeps the generated sources there for inspection.

[fetch.sh](fetch.sh) downloads 13 Lean sources from [Halit Ziya Kartal's v10 submission](https://github.com/bigospeedrun/verifier/tree/711db82178af98beddcb5a8b2be5a0ec9388b075/submissions/dft/halitziyakartal-halitziyav10-logception2) ([PR #398](https://github.com/bigospeedrun/verifier/pull/398)). [rate.py](rate.py) checks the [SHA-256 of each file](upstream.sha256) before writing a new build. Only `WorkModulus.lean` and `Q64Install.lean` change. Each depth gets a fresh compilation of all 13 modules followed by `AllLengths.lean`.

To reuse an unmodified local copy, pass the directory containing `Submission/` to `sh lean/check.sh /path/to/submission`. To check only the 16-level version and inspect the changes, run

```sh
work=$(mktemp -d)
sh lean/fetch.sh "$work/v10"
python3 -B -S lean/rate.py "$work/v10" "$work/16" --levels 16
diff -u "$work/v10/Submission/Q64Install.lean" "$work/16/Submission/Q64Install.lean"
```

The diff is expected to show changes. Use `--prepare-only` to generate the sources without invoking Lean. The driver rejects a failed build, a `sorry` diagnostic or a missing or unexpected axiom report. At each depth it requires these three reports.

```text
'Pro9.B10.LineWalsh.refined' depends on axioms: [propext, Classical.choice, Quot.sound]
'Pro9.B10.Q64.solver' depends on axioms: [propext, Classical.choice, Quot.sound]
'Pro9.B10.LineWalsh.allLengths' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## What Lean checks

The theorem `Pro9.B10.LineWalsh.allLengths` assumes a `Venue` satisfying the upstream `Char0`, `Quarter`, `PhaseLaw`, `Dual` and `Reflect` classes. For each checked depth the programs `order` and `solve` are fixed **before** quantifying over the input length and input values.

* For every positive length, the runs are valid, their peak bounds are polynomial, and the output equals `freq n (signedRoot false n) x`. In the upstream convention this is the sum of $x_j$ times $\mathrm{knot}(n)^{ij}$ over $0\le j \lt n$ at output index $i$.
* The cost satisfies `o.work + 1 + r.work ≤ W n`. This includes the work of the two programs and the intervening root query.
* The predicate `Refined W` gives an eventual integer bound. Use Lean’s convention `Nat.log2 0 = 0` and write $L_0=n$, $L_{j+1}=\lfloor\log_2 L_j\rfloor$ and $u=L_4$. For some natural numbers $B,T$ and every $n\ge T$,

```math
W(n)^2 \le B n^2 L_1 L_2^2 (L_3+1)^2\,2^{S_1(u)}.
```

Here $S_1$ is `shortRate` in the generated `Submission/WorkModulus.lean`. The proof of `refined` in `Submission/Q64Install.lean` applies the upstream `invoiceFast` estimate. [AllLengths.lean](AllLengths.lean) combines it with the execution theorem for the same programs.

## What changes from Kartal v10

At five levels the Walsh program stays fixed. [rate.py](rate.py) changes the weight in the cost induction. With $Y(0)=1$ and $Y(x)=1+\lfloor\log_2 x\rfloor$ for $x\ge 1$, the new candidate exponent is

```math
S_1(a)=a(a+1)/2+aM(a),\qquad M(a)=680+10Y(Y(a)+1).
```

The induction uses the smaller of the original exponent and this candidate. A pointwise reduction alone could leave insufficient budget for the recursive calls. The lemma `shortStep` proves a gap of at least $a+M(a)$ between consecutive candidate exponents for $a\ge1$. The modified `ratioStep` uses a bound on the actual cost constant to establish the required gap for the minimum.

At eight and sixteen levels, [levels.py](levels.py) also changes the program, including the panel schedule and work reserves. For these depths $b$, the correction uses repeated application of $Y$.

```math
M_b(a)=88b+244+10Y\bigl(Y^{\circ(b-5)}(Y(a)+1)\bigr).
```

The effect is on a lower-order iterated logarithm. For example, taking the base-2 logarithm of the work bound after dividing by $n\sqrt{L_1}L_2$ gives $u^2/4+5u\log_2^{\circ 13}u+O(u)$ at 16 levels. This last asymptotic simplification is a hand calculation. The Lean proof ends at the integer inequality.

The proof covers three fixed programs. It makes no claim about choosing the depth as a function of the input. The Mathlib specialization to complex numbers and the official competition statement are outside this check.
