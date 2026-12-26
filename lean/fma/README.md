# Lean proofs for the 7/3 FFT coefficient

For the two schedules in the [short proof](../../bridge/SHORT-PROOF.md), Lean verifies the following inequality. Write $N=2^m$ and count each signed real addition, subtraction, multiplication or FMA as one gate.

```math
7mN-6N \le 3T_m \le 7mN .
```

Thus $T_m=(7/3)N\log_2 N+O(N)$ for these schedules. The lower inequality describes their own counts. It gives no lower bound on other FFT algorithms.

## Run from the repository root

```sh
elan toolchain install leanprover/lean4:v4.35.0
python3 lean/fma/check.py
python3 -B bridge/proof_steps.py --bases
```

Skip the first command if Lean 4.35.0 is on your PATH. The [driver](check.py) compiles the seven modules in a fresh directory, with only the Lean standard library. It treats warnings as errors and checks the reported theorem dependencies against `propext`, `Classical.choice` and `Quot.sound`. No source downloads are needed for these modules. The last command independently checks the small circuits and local algebra in Python.

## Reflect

[Reflect.lean](Reflect.lean) counts the [Reflect schedule](../../reflect/README.md#one-recurrence). `valid` rules out underflow in the inventory, `collapse` eliminates the two auxiliary costs and `compact` proves equivalence to a single recurrence. For the complex schedule, `sevenThirds` proves

```math
72T_m=(168m-145)2^m+504-8(-1)^m,\qquad m\ge3.
```

`linearTerm` bounds the residual after the two main terms by giving its two exact values. `realExact` proves the corresponding real-input formula from 16 points on. The Bridge inequality above is specific to Bridge. Comparing the two schedules at the same size, `bridgeSaving` gives the exact difference and `strictlyFewer` proves it is positive for every power of two from 16 onward.

`fiveGates` and `localOutputs` verify both direct and reciprocal forms of the local program, with either sign and a supplied inverse. They do not prove that the required operands are available everywhere. Run `python3 -B lean/fma/check.py --reflect-audit` for the additional finite inventory checks. No all-length orientation theorem or extraction from the Python implementation is assumed.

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

The algebra works over a commutative ring under explicit root and coefficient hypotheses. The proofs do not construct the complex exponentials in Mathlib. The semantics, local rewrites and schedule counts are separate arguments. In particular, `recursiveSevenThirds` pairs the semantic theorem with the count theorem. The remaining connection from local rewrites to a globally shared, pruned circuit is explained in the [construction](../../bridge/PROOF.md). Lean does not extract a gate count from the Python generator or verify the C++ kernels. The refined count takes the 16- and 32-point costs and the two-gate saving as schedule inputs.

The [arbitrary-length Lean proof](../README.md) concerns a different exact arithmetic model.
