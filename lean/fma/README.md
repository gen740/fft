# Lean proofs for the 7/3 FFT coefficient

[Reflect](Indexed.lean) has a single circuit theorem for the DFT outputs and the exact cost at every power of two. [Bridge](Witness.lean) has a separate construction for its basic schedule. Count one signed real addition, subtraction, multiplication or FMA as one gate.

## Run from the repository root

```sh
elan toolchain install leanprover/lean4:v4.35.0
python3 lean/fma/check.py
python3 -B bridge/proof_steps.py --bases
```

Skip the first command if Lean 4.35.0 is on your PATH. The [driver](check.py) compiles the modules in a fresh directory, with only the Lean standard library. It treats warnings as errors and checks the reported theorem dependencies against `propext`, `Classical.choice` and `Quot.sound`. No source downloads are needed for these modules. The last command independently checks the small circuits and local algebra in Python.

## Reflect

Start with [`ReflectFFT.Full.Circle.indexedDFT`](Indexed.lean). For each $m\ge0$, one run starts with the $2N$ input coordinates, $N=2^m$. For every index $k<N$ it supplies two wires equal to the real and imaginary parts of the positive-exponent, unnormalized DFT bin. The run and the two wire choices precede the quantifier over samples. Every signed FMA reads two existing wires and has an input-independent scalar coefficient. No final scale is left to the caller.

For $m=0,1,2$ the counts are $0,4,16$. For $m\ge3$ the same theorem gives

```math
72T_m=(168m-145)2^m+504-8(-1)^m.
```

The [wire theorem](AllPowers.lean) supplies a context for all outputs. [`addresses`](Indexed.lean) realizes the whole context in a single finite instruction sequence. After $g$ gates each operand index lies in $[0,2N+g)$. Each instruction prepends its result and shifts prior indices by one. The two fixed addresses for each bin are read directly. `Code.length` checks the instruction count by traversing the program. `exampleCounts` includes 21,838 at 1,024 points and 2,314,702 at 65,536 points.

This is an existence and exact arithmetic result. It gives no optimality, floating-point accuracy or timing guarantee.

### Scalar and root assumptions

The proof uses the Lean standard library. `Circle` describes a commutative ring with conjugation, admissible scalars equal to the fixed elements, reciprocals of nonzero scalars, a scalar half, $-1\ne1$, $i^2=-1$ and a sequence of unit roots $w_0=i$, $w_{j+1}^2=w_j$. For the paper take the complex numbers, real scalars, ordinary conjugation and $w_j=\exp(2\pi i/2^{j+2})$. This specialization is mathematical. The repository does not import Mathlib or construct its analytic exponential in Lean.

[`order`, `proper` and `angleExists`](AllPowers.lean) derive exact dyadic order, nonvanishing of the relevant coordinates, and admissible tangent and reciprocal coefficients. `eighthRoot` derives the equal-angle coefficient. No hypothesis supplies a schedule, a wire, an FFT identity or a sharing solution. The auxiliary [`Roots`](ReflectSpectrum.lean) record used by the induction is constructed from `Circle`.

### Why the sharing works

[Run](Circuit.lean) appends one scalar gate at a time. [Build](ReflectPorts.lean) packages a run with facts that remain true after further gates are appended. This permits two child runs to be combined in one context. A signed input can be folded into the next accumulator sign. A scaled operand can only be used with its coefficient folded into the next multiply. The final [output proof](ReflectCircuit.lean) requires actual wires.

The induction uses two partial results. Write $N=4r$.

* A real child leaves the two operands of each final butterfly accessible. Except for the quarter bin, the parent can issue either side of each pair, or both.
* The paired child computes the sum and difference of two real transforms. It retains one side of each DC/Nyquist pair with its correction. The caller chooses the first side. The second agrees at lengths 4 and 8, and agreement flips when the length quadruples. At the quarter bin it keeps a difference and a correction for each coordinate. The eight-point pair supplies both sides there.

For example, let two butterflies supply $u,z$ from pairs $(u,v),(w,z)$. With sum corrections $u+v,w+z$ the three gates are $d=u-cz$, $d+c(w+z)$ and $(u+v)-d$. They return $u+cw,v+cz$. With difference corrections take $d=u+cz$ and subtract $c(z-w)$ or $u-v$. [`link` and `tips`](ReflectPorts.lean) prove the two identities and compatibility of the endpoint choices. [`pruned`](Pruned.lean) handles matching rotations when just one diagonal survives.

### From the partial runs to the count

Let $U_m,V_m$ be the real and paired costs before completing the omitted outputs. The [four-point](ReflectSeeds.lean) and [eight-point](EightPorts.lean) runs give $(U_2,V_2)=(4,13)$ and $(U_3,V_3)=(13,44)$. For $m\ge4$ set $Z=U_{m-1}+V_{m-2}$ and let $e=1$ if $m=5$, otherwise $0$. The [three merges](ReflectMerge.lean) use the following gates. There are $r/2-1$ interior groups. Only $k=r/4$ requires the extra term.

| Result | Children | Endpoints | Per interior group | Extra |
|---|---:|---:|---:|---:|
| Real, partial | $Z$ | 4 | 8 | $1-e$ |
| Paired, partial | $2Z$ | 26 | 40 | $2(1-e)$ |
| Complex, complete | $2Z$ | 30 | 40 | $2(1-e)$ |

The [frequency proof](ReflectSpectrum.lean) derives the four split bins from the defining Fourier sums and proves coverage under reflection. [`allOpen`](ReflectCircuit.lean) constructs the two partial runs by simultaneous induction. `allClosed` combines the children and `complexBins` recovers the natural-order bins. `matchesCost` connects the actual gate counts to [the recurrence](Reflect.lean), so the theorem never credits a saving merely because a candidate link exists. The [eight-point complex seed](Eight.lean) uses 47 gates.

### Independent implementation checks

Run `python3 -B lean/fma/check.py --reflect-audit` to regenerate [closed](../../reflect/proof8.py) and [open](../../reflect/proof_ports.py) base proofs from the direct instruction stream and compare graph inventories with Lean through 16,384 points. Python supplies the measurements. [Orientation.lean](Orientation.lean) checks parity for the modeled roles. These finite comparisons are separate from the circuit theorem, which does not verify the Python scheduler or the C++ kernels. The earlier [spectrum](Spectrum.lean) and [link](Links.lean) lemmas can also be checked independently.

## Bridge: from Fourier sums to gates

1. [Split.lean](Split.lean) defines a Fourier bin as a finite sum. The theorem `fourBins` splits the input into the even, $4j+1$ and cyclic $4j-1$ subsequences, then derives the four natural-order outputs. The file also checks the two- and four-point bases and index coverage.
2. [Recursive.lean](Recursive.lean) proves `recursiveCorrect` by induction over all powers of two starting at two. Its `RootTable` states the required relations between successive roots, quarter turns and twiddle coordinates. The computation here specifies bin values. The work estimate uses a shared schedule.
3. [Butterfly.lean](Butterfly.lean) proves that keeping opposite sides of the odd children suffices to form both sums in three scalar gates per coordinate pair. It also proves the scaled-output, recovery-sign and equal-angle identities.
4. [Rotation.lean](Rotation.lean) defines an indexed straight-line program. Each signed FMA can read only earlier wires. `fiveCost` counts five instructions, and `complexRotation` checks the four scaled outputs for both choices of retained child and both rotation branches. The reduced coefficient $t$ has a supplied inverse $s$ with $st=1$.
5. [Merge.lean](Merge.lean) connects that program to the original Fourier sums. Given the child values, their sums and the retained side, `mergeBins` proves that the four final butterflies return the four requested bins. `mergeZero` handles the zero angle without a reciprocal.
6. [Count.lean](Count.lean) tracks interior gates and the number of scalar output pairs separately. A full output costs two gates per pair, a retained side costs one. The theorems `simpleSevenThirds` and `refinedSevenThirds` establish the bound above for every depth of each schedule.

## Bridge exact counts

At $N=4r$, two odd children omit $2r$ gates in total. The shared sums cost $3r$, rotations cost $2+5(r-1)$, and the final outputs cost $8r$. The increment over three full child transforms is $14r-3$. The refined schedule saves two further gates at the equal angle.

| Schedule | First sizes and costs | Increment | Cost at 1,024 |
|---|---|---|---:|
| Simple | 2 → 4, 4 → 16 | $7N/2-3$ | 22,814 |
| Refined | 16 → 127, 32 → 323 | $7N/2-5$ | 22,240 |

The exact theorems use integers. With $L_m$ for the simple schedule and $T_m$ for the refined schedule, they give

```math
18L_m=(42m-19)2^m+27+(-1)^m \qquad (m\ge1),
```

```math
144T_m=(336m-233)2^m+360+152(-1)^m \qquad (m\ge4).
```

## Bridge proof scope

The algebra works over a commutative ring under explicit root and coefficient hypotheses. The proofs do not construct the complex exponentials in Mathlib. For the basic construction, [Circuit.lean](Circuit.lean) tracks the available scalar wires after each gate. [Join.lean](Join.lean) and [Assemble.lean](Assemble.lean) construct the shared merge. [Witness.lean](Witness.lean) proves `bridgeCircuit` by induction. Its initial wires are input projections. One run makes all bins available and costs exactly

$$
T_m = (42m-19)2^m/18 + 3/2 + (-1)^m/18, \qquad m \ge 1.
$$

This result assumes `RootTable` and `Factors`, which supply input-independent twiddle relations and admissible coefficients. It covers 22,814 gates at 1,024 points. The refined 22,240-gate construction still has separate semantic and schedule checks. Lean does not extract a gate count from the Python generator or verify the C++ kernels. The refined count takes the 16- and 32-point costs and the two-gate saving as schedule inputs.

The [arbitrary-length Lean proof](../README.md) concerns a different exact arithmetic model.
