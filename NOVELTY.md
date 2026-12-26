# Prior-art audit

**Update, 26 December 2026:** the complex construction now has leading coefficient 7/3, rather than 5/2. See [the new construction's focused literature comparison](bridge/rotation/prior.md). The audit below remains useful for the earlier 5/2 construction and its independently derived comparator; it is not a claim that 7/3 is a globally optimal or historically first bound.

## Scope and conclusion

The exact finite-size construction is a candidate improvement over published, explicit power-of-two FFT constructions using scalar real add/subtract/multiply/FMA at unit cost, with input-independent constants precomputed and unscaled DFT output. It is **not** a claim of optimality, of an unrestricted asymptotic record, or of novelty of the leading coefficient 5/2 on its own.

The strongest comparator for isolating the new work is not just Linzer–Feig (1993). A straightforward construction combining the 2023 FFT/Walsh separation with the multiply-add Walsh family published by Jacob Sussman in October 2026, and the usual scaled FMA merge, already gives a leading coefficient of 5/2. Sussman's README expressly says he has not applied his Walsh count to the Fourier transform. The combination below is our derived comparator, not a previously published FFT theorem attributed to him.

The candidate contribution is the *additional finite-size savings* from merging across transform boundaries, special-angle rotations, orientation compatibility and partial Walsh outputs, with exact equivalence checks and an explicit formula for every power of two. The weighted four-point identity itself is related to the classical 7-operation Walsh circuit. We have not found a prior source giving the complete cross-boundary construction or its exact count, but that is a literature-search result, not proof of priority.

## Derive the stronger baseline

Let N=2^m. In the Alman–Rao-style decomposition, terminal Walsh lengths sum to N per real lane. Write W_m for their aggregate textbook cost. The recurrence is

$$W_0=0,\ W_1=2,\ W_m=W_{m-1}+2W_{m-2}+N/2.$$

Solving gives

$$W_m=N(m/3+4/9)-(4/9)(-1)^m.$$

Linzer–Feig's cost is
$$L_m=(8m/3-16/9)N+2-(2/9)(-1)^m.$$

The scaled FMA merge plus the textbook Walsh leaves has this count. Sussman's Walsh family costs (3d+1)2^d/4 for a leaf of size 2^d, so replacing the leaves saves (W_m−N)/2 across both real lanes. It yields
$$B_m=L_m-(W_m-N)/2=(5m-3)N/2+2.$$

Thus the leading coefficient 5/2 follows from known ingredients before any cross-boundary merge. Using the 19-operation 8-point Walsh circuit in place of that family's 20-operation 8-point leaf gives the more demanding derived comparator
$$F_m=B_m-2\max(0,m-4)^2.$$

For real input the baseline is F_m/2−N+2. These are the counts of the repository's unmerged FMA construction, not a lower bound on what any rearrangement of prior ideas could achieve.

| N | Linzer–Feig complex | Derived baseline F_m | Proposed C_m | Additional saving | Derived baseline real | Proposed T_m |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 52 | 50 | 48 | 2 | 19 | 19 |
| 16 | 144 | 138 | 128 | 10 | 55 | 54 |
| 32 | 372 | 352 | 328 | 24 | 146 | 142 |
| 64 | 912 | 858 | 808 | 50 | 367 | 358 |
| 1024 | 25488 | 23994 | 23120 | 874 | 10975 | 10826 |
| 65536 | 2679696 | 2522850 | 2463044 | 59806 | 1195891 | 1185080 |

The further complex reduction is linear in N to leading order, not a smaller N log N coefficient. The final count is approximately (5m/2−29/12)N, whereas F_m is approximately (5m/2−3/2)N. The difference is (11/12)N plus smaller terms. At 1024 the incremental improvement is 3.64%; at 65,536 it is 2.37%.

## Direct comparisons with published work

| Work | Relevance / comparison |
|---|---|
| [Linzer & Feig (1993)](https://doi.org/10.1090/S0025-5718-1993-1159169-0), [implementation paper](https://research.ibm.com/publications/implementation-of-efficient-fft-algorithms-on-fused-multiply-add-architectures) | Same scalar FMA count; complex leading coefficient 8/3, real 4/3; exact complex 8/16/32-point counts 52/144/372. |
| [Coppersmith, Feig & Linzer (1994)](https://doi.org/10.1109/78.285664) | Seven-operation 4-point Walsh circuit and 7/8 Walsh leading coefficient, not a new local principle here. When both upper butterflies use the same coefficient, the four-point weighted layout is a signed/permuted Walsh transform of scaled input coordinates. |
| [Goedecker (1997)](https://doi.org/10.1137/S1064827595281940), Takahashi (2003, [author's publication list](https://www.hpcs.cs.tsukuba.ac.jp/~daisuke/pub-j.html)) | Scaled FMA kernels and radix-16 extension. Takahashi's later book, section 6.8, compares complex FMA radix-4/8 leading 11/4, split-radix 8/3, FMA radix-16 87/32. |
| [Voronenko & Püschel (2004)](https://users.ece.cmu.edu/~yvoronen/pubs/fma.pdf), [2007 expanded paper](https://doi.org/10.1109/TSP.2007.896116) | SPIRAL automatically rewrites general linear transforms into FMA circuits. Its 2004 Table 1 reports complex 52/144/372 and real 20/58/156 for 8/16/32. Our counts are 48/128/328 and 19/54/142. The 2007 method propagates multiplications but preserves the mathematical addition count; it separately identifies the classic seven-operation Walsh rewrite as an addition-reduction technique. |
| [Johnson & Frigo (2007)](https://math.mit.edu/~stevenj/papers/JohnsonFr07.pdf) | Reduced standard real FLOPs via scaling. The standard FLOP metric differs from counting FMA as one, and a conversion/optimization is needed before directly comparing counts. |
| [Alman & Rao (2023)](https://arxiv.org/abs/2211.06459) | DFT/Walsh factorization, Lemma 1.1/Algorithm 3. 15/4 standard FLOP leading coefficient, not the same metric. Their decomposition is a starting point, not our novelty. |
| [Caprioli (2025)](https://arith2025.org/proceedings/215900a045.pdf#page=8) | Same arithmetic metric (flaps); proposed 2,8 split-radix implementation has coefficient 3.25 and explicitly cites the superior Linzer–Feig value 8/3. |
| [Bergach (2026)](https://arxiv.org/abs/2604.00567) | Selects tan or cot according to the smaller ratio, maintaining six FMAs for a radix-2 complex butterfly. A bounded rotation-ratio choice is not novel here. |
| [Sussman (2026)](https://github.com/jacobalansussman/wht-fewer-operations) | Lean-checked 3/4 Walsh family and 19-operation 8-point Walsh circuit. Applies to exact unscaled Walsh output; no Fourier count is claimed. Leads directly to B_m/F_m above with the known FFT decomposition. |

Other exact-arithmetic FFTs have been announced with sub-N-log-N asymptotic work. The [OpenAI September 2026 manuscript](https://github.com/openai/math/blob/main/preprints/An-explicit-power-saving-for-the-exact-discrete-Fourier-transform-September-25-2026/main.pdf), [November 2026 finite Fourier manuscript](https://github.com/openai/math/blob/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), [Yao & Liu](https://arxiv.org/abs/2611.01257) and [Big O Speedrun's verified leaderboard](https://bigospeedrun.com/exact-dft) address unrestricted exact-arithmetic asymptotics; the finite circuit coefficient can be very large and no competitive 1024-point codelet is established by these theorems. In an unrestricted linear circuit model, complex linear gates can be simulated with a constant number of real arithmetic operations, so a genuinely sub-N-log-N gate upper bound also rules out an absolute N-log-N leading-constant record in that model. This is why we claim neither the best asymptotic complexity nor an ultimate minimum.

## Modern FFTW scalar-count comparison

FFTW 3.3.11 (NEON build on M3 Max), using its planner's documented `fftw_flops` API, same unscaled complex split-DFT contract, PATIENT, input preserved and SIMD disabled to avoid confusing scalar and vector instruction counts. The scalar plan on this system reported the following add+mul+FMA totals.

| N | FFTW scalar PATIENT plan | Proposed exact scalar flaps |
|---:|---:|---:|
| 8 | 56 | 48 |
| 16 | 160 | 128 |
| 32 | 424 | 328 |
| 64 | 1088 | 808 |
| 128 | 2624 | 1932 |
| 256 | 6016 | 4500 |
| 512 | 13824 | 10280 |
| 1024 | 31232 | 23120 |
| 2048 | 71680 | 51364 |

FFTW is a speed-adaptive implementation rather than an exhaustive minimum-arithmetic search. Its [manual](https://fftw.org/fftw3_doc/Using-Plans.html) warns that FMA counts can be approximate; different plans may have different counts. The SIMD plan's API counts can be vector-codelet counts (e.g. 16,000 for one 1024-point NEON plan), so they cannot be compared directly to our real-scalar count. For timing see [native benchmarks](native/README.md), which use SIMD enabled on both sides.

## What remains to establish

1. Independent expert review of the all-length orientation/compatibility proof.
2. Wider search of older hardware synthesis/constant-coefficient transform literature and newer automatically generated circuit repositories. This audit found no identical cross-boundary schedule, but cannot establish global priority.
3. An independently reproduced reference FFT with Sussman's leaf construction and the same merge/rotation rules, beyond the derived comparator above, and a comparison to modern SPIRAL-generated circuits.
4. For a performance claim, benchmark additional input sizes, architectures and libraries; the current M3 Max result only supports the named 1024-point contract.

Suggested language for a research announcement: "An explicit FMA-oriented FFT construction for power-of-two sizes with reduced finite-size arithmetic counts; 23,120 scalar operations for a complex length-1024 DFT. In addition to the known Walsh improvement, overlapping transform boundaries removes 874 operations relative to a straightforward composition of the known ingredients." Request prior art and independent verification rather than assert a world record.
