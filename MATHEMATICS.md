# Construction and operation counts

We compute the unnormalized, positive-exponent DFT
$$X_k=\sum_{j=0}^{N-1}x_j e^{2\pi i jk/N},\qquad N=2^m.$$
The complex transform returns all bins in natural order; the real transform returns bins 0 through N/2. Coefficients independent of the input are precomputed. Each scalar operation of the form ±a ± cb (including addition/subtraction when c=1) counts as one arithmetic operation (a *flap* in [Caprioli 2025](https://arith2025.org/proceedings/215900a045.pdf)). This is not the ordinary FLOP count, nor the number of machine instructions including loads, stores, spills and explicit sign changes. Sign choices are folded into arithmetic operations in this model.

## 1. Split-radix with a Walsh transform

Following [Alman and Rao](https://arxiv.org/abs/2211.06459), view a subproblem as the tensor product of a length-n DFT and a length-g Walsh–Hadamard transform. The children have dimensions (n/2,g) and (n/4,2g); a leaf with n=1 or 2 is a Walsh transform of length ng.

Let r=n/4; let U,W be the even-branch outputs at k and k+r; let B,C be the Walsh sum and difference of the odd branches corresponding to residues +1 and −1 modulo 4. For θ=2πk/n, Z=iC, the four outputs are
$$
U\pm(\cos\theta B+\sin\theta Z),\qquad
W\pm(-\sin\theta B+\cos\theta Z).
$$
With c=max(cos θ,sin θ), v=min(cos θ,sin θ)/c, compute
$$
(P,Q)=\begin{cases}(B+vZ,Z-vB)&\cos\theta\ge\sin\theta,\\
(Z+vB,vZ-B)&\text{otherwise}.
\end{cases}
$$
The final outputs are U±cP and W±cQ. The angle zero uses only eight real additions, other angles use twelve real operations including FMAs. A merge costs 3n−4 per g.

## 2. Merge adjacent butterfly pairs

Consider a scalar two-by-two butterfly pair:
$$A_r=X+(-1)^r aY,\quad B_q=Z+(-1)^q bW,\qquad r,q\in\{0,1\}.$$
The two retained lower outputs A_r and B_q feed different upper butterflies. The two desired primary upper outputs (up to signs) are
$$p=A_r+\sigma cB_{1-q},\quad q'=A_{1-r}+\tau cB_q.$$
Instead of computing both outputs of both lower butterflies, form z=A_r+εcB_q, where ε=±1. Then
$$
p=\begin{cases}z+2\sigma cZ&\sigma\ne\epsilon,\\z-2\sigma c(-1)^q bW&\sigma=\epsilon,\end{cases}
\quad
q'=\begin{cases}2X-z&\tau\ne\epsilon,\\z-2(-1)^r aY&\tau=\epsilon.\end{cases}
$$
Each primary output takes one FMA. Each omitted opposite upper output, if needed, is recovered from P=x+s cy by 2x−P or P−2s cy. Thus eight scalar arithmetic operations become seven. The factors 2c, 2bc and 2a are input-independent.

If one of X,Y and one of Z,W are retained by preceding merged butterflies, let d_a,d_b indicate the second rather than the first input. A choice of ε exists exactly when
$$d_a\oplus d_b=[\sigma\ne\tau].$$
If at least one side is unconstrained, it can always be satisfied. The fixed orientation rule in [diamond_emit.py](diamond_emit.py) is:
| Next role of u | Next role of v | Imaginary b | Imaginary v | Orientation bit |
|---:|---:|---:|---:|---:|
|0|1|0|0|1|
|1|1|1|0|1|
|0|0|1|0|1|

All other entries are zero. A role bit is 1 for the second lower cell in the next pair, 0 otherwise, including an unattached cell. The final row is used for the special-angle version only. The construction's parity conditions are derived in the original all-length case analysis in [PROOF-DETAILS.md](PROOF-DETAILS.md). The verifier checks the generated proof without assuming this rule.

## 3. Special-angle rotations

For t=tan(π/8), consider two rotations (x+ty,y−tx) and (y+tx,−x+ty). Their chosen primary output has the form P=ηx+ty, η=±1. The other output S=y−ηtx satisfies
$$tS=P-\eta(1+t^2)x,\qquad S/t=-P+(t+1/t)y.$$
Each is one FMA; the next consuming butterfly uses the corresponding inverse scale in its precomputed coefficient. No scaling remains on a final output. This enables an additional class of overlapping butterflies.

## 4. Count the recursion

Let A_h be the weighted number of subproblems h powers of two below the root. The child weights give
$$A_0=A_1=1,\quad A_h=A_{h-1}+2A_{h-2}=\frac{2^{h+1}+(-1)^h}{3}.$$
In a length-2^d Walsh leaf, overlapping adjacent stages reduces the cost to (3d+1)2^d/4 per real lane. Using the split-radix merge cost from section 1, summing leaf and merge costs gives (5m−3)N/2+2 for the complex transform before the cross-boundary merges.

In the table, W denotes a Walsh butterfly, E an equal-angle combine at k=n/8, U,V the even/odd-output merge butterflies, and R a rotation. Write e=(−1)^m.

| Cross-boundary class | Total pairs |
|---|---:|
| VEUV | (N−e−3)/3 |
| WWUU + WWVV | (N+2e−6)/3 |
| WWEE | (N/4−e−3)/3 |
| Special-angle VVRR | (N/2+e−3)/3 |

The first three classes save 3N/4−4, so the complex cost with overlapping sum/difference butterflies alone is
$$D_m=\frac{10m-9}{4}N+6.$$
The rotation class saves the last row, giving
$$R_m=D_m-\frac{N/2+(-1)^m-3}{3}.$$

Finally, an eight-point Walsh subproblem whose next stage uses only two output pairs admits a partial-output realization saving an additional instruction per real lane. Let
$$l=z_4-z_2,\ b=z_3+z_5,\ c=z_0+z_6,\ d=z_7-z_1,\ e=b+c,\ h=l+d.$$
For the Sylvester Walsh output y, y_7=2e−y_0 and y_3=y_4+2h. Omitting y_7,y_3 while retaining e,h makes the required outputs and available intermediates in seventeen rather than eighteen operations. A binary linear change of indices sends the requested pairs to (0,7),(4,3), as detailed in the proof notes. There are max(0,m−4) relevant paths, and two real lanes. Hence for m≥3 the final complex bound is
$$\boxed{C_m=\frac{10m-9}{4}N+6-\frac{N/2+(-1)^m-3}{3}-2\max(0,m-4)}.$$
For m=1,2 the counts are 4,16. The real-input construction removes redundant conjugate bins, uses one real Walsh lane, and applies the analogous boundary merges and partial-output cases. Its cost for m≥3 is
$$\boxed{T_m=\frac{15m-23}{12}N+\frac{27+(-1)^m}{6}-\max(0,3m-14)}.$$
For m=1,2 the counts are 2,6. Thus the leading coefficients are 5/2 and 5/4 respectively. These are constructive **upper bounds**, not lower bounds or optimality claims.

## Verification scope

The independent symbolic verifier checks a reference transform against the DFT decomposition and then checks local equalities of the proposed straight-line program by exact formal Laurent-polynomial identities (using the cosine relations and √2 identities). It requires correct output order and no residual scaling, and counts every emitted scalar arithmetic instruction. The recursive count above is the all-length argument; finite symbolic checks support it but are not themselves a proof for arbitrary m. Floating-point error and speed are separate empirical properties.

The algorithm combines known split-radix/Walsh techniques with overlapping stages, special-angle handling and a fixed orientation rule. The derivation is not a claim that all ingredients are new. The orientation rule was selected in an assisted exploration; an independent parity-based solver can also reproduce that choice.
