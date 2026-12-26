# Appendix: FFTs with non-power-of-two lengths

The general-angle fusion also works with odd factors. We tested complex, unnormalized, natural-order transforms at 40, 1000 and 1536 points, using the same scalar arithmetic metric as the main construction. Odd-length leaves use radix-3 or radix-5 DFTs.

## Arithmetic counts

| Method | 40 | 1,000 | 1,536 |
|---|---:|---:|---:|
| Mixed split-radix control | 572 | 30,252 | 42,328 |
| Fuse Walsh → rotation | 559 | 29,879 | 40,365 |
| Fuse child → Walsh → rotation | 549 | **29,629** | **38,487** |
| Guard small angles | 549 | 29,673 | 38,647 |
| Cooley–Tukey + old 5/2 kernel, scaled twiddles | 548 | 29,748 | 39,022 |
| Cooley–Tukey + new kernel, scaled twiddles | 543 | 29,623 | 37,957 |
| Good–Thomas + old 5/2 kernel | 496 | 28,016 | 36,984 |
| Good–Thomas + new kernel | **491** | **27,891** | **35,919** |

The same-split comparison reduces 623 operations at 1,000 points (2.06%) and 3,841 at 1,536 (9.07%). The coprime Good–Thomas decomposition is a stronger control and gives the lowest count in this experiment: it removes inter-factor twiddle multiplications by reindexing [Good (1958)](https://doi.org/10.1111/j.2517-6161.1958.tb00300.x). Replacing only its old power-of-two kernel reduces 125 and 1,065 operations, respectively. These are constructive counts, not comparisons with all known mixed-radix algorithms or measured runtime.

## Why the fusion still works

For n = 4r, use the same odd residues +1 and −1, and the same general-angle rotation identity as in the [main proof](../PROOF.md). When r is even, a child delivers pairs of outputs U ± V at frequencies k and k+r/2. For the corresponding D and G outputs, retain D(k) and G(k+r/2). Set S = D(k) + G(k+r/2). Recover the Walsh sums at both frequencies as S + 2V_G and S − 2V_D. Recover differences from the retained input whenever needed. Both real and imaginary lanes retain the same side (D or G) at each frequency, so the rotation pair can use either identity C = 2D − B or C = B − 2G. Temporary secondary-output scaling is absorbed into the final butterflies. All output values remain unscaled.

The unmodified split-radix merge costs 4n−4: 12 operations for k=0 and 16 for each of the remaining r−1 frequencies. When r is even, r fusions across the child-to-Walsh boundary and r−1 fusions across the Walsh-to-rotation boundary save 2r−1 operations. The resulting merge costs 7n/2−3.

Consequently, for fixed odd d with a correct finite-size DFT base, n = d·2ᵐ, m ≥ 3:

```math
T_m = T_{m-1} + 2T_{m-2} + \frac72 n - 3.
```

The leading coefficient is 7/3 for fixed d, with an O_d(n) term. The small-length and special-angle refinements used in the main power-of-two construction are not included here. This does not establish a 7/3 bound uniformly across arbitrary odd factors, and Good–Thomas composition independently transfers the power-of-two coefficient to fixed coprime odd factors. The additional result here is that the actual cross-boundary fusion itself works in a mixed recursion.

## Verification

[results.csv](results.csv) records full floating-point basis tests (2N real input basis vectors), independent direct DFT random-vector tests, and every real Fourier-matrix coefficient in two prime fields (4N² entries per field). These modular checks are independent tests, not an exact real-field proof by themselves; the algebraic decomposition, gate scaling invariant and identities above explain the equivalence. All tested cases passed. At 1,000, the combined fusion's max observed basis-component error was 2.57e-14; the guarded version reduced this to 3.29e-15. The recurrence was separately checked against emitted arithmetic counts for 41 lengths with d = 1, 3, 5, 15, 125 ([recurrence.csv](recurrence.csv)).

```sh
cd bridge/appendix
python3 -B experiment.py --out /tmp/mixed-results.csv 40 1000 1536
python3 -B check_recurrence.py | cmp - recurrence.csv
```

The experiment needs Python 3.13+ and clang++ (C++20). It does not depend on the original general optimizer or its search history.
