# A complex FFT with leading coefficient 7/3

## Transform and cost model

Let $N=2^m$ and $X_k=\sum_{j=0}^{N-1}x_j\exp(2\pi i jk/N)$. Real and imaginary parts are independent real inputs. The transform uses a positive exponent and returns unnormalized outputs in natural order. For $N=1$, wiring suffices.

Each real addition, subtraction, multiplication or FMA costs one operation. Gates can select operand signs. Every instruction has the form $\pm x\pm c y$, so there are no standalone multiplications. Consumers absorb internal scale factors into their coefficients. Constants are independent of the data and computed in advance. $T_m$ counts all data-dependent work, including recovery and every output. The identities hold in exact arithmetic. IEEE 754 rounding can differ from a direct DFT.

## Recursive decomposition

Write $n=2^j$ and $r=n/4$. For $j\ge6$, form three DFTs with input indices taken modulo $n$.

$$
A=F_{2r}(x_{2l}),\quad D=F_r(x_{4l+1}),\quad G=F_r(x_{4l-1}).
$$

For $0\le k<r$, set $B=D_k+G_k,\ C=D_k-G_k,\ Z=iC,\ \theta=2\pi k/n$ and $\alpha=\cos\theta,\ \beta=\sin\theta$. The even branch has period $2r$ in frequency. The odd branches carry factors $\exp(\pm i\theta)$, which pick up factors of $\pm i$ whenever the frequency increases by $r$. In each pair below the first output takes the plus sign.

$$
 X_{k},X_{k+2r}=A_k\pm(\alpha B+\beta Z),\qquad
 X_{k+r},X_{k+3r}=A_{k+r}\pm(-\beta B+\alpha Z).
$$

[Alman–Rao, Algorithm 2](https://arxiv.org/pdf/2211.06459#page=7) gives this decomposition with sums and differences taken after the odd-branch DFTs. Call the two real sum/difference butterflies H and the final butterflies U and V. At $k=0$ no rotation is needed. At $2k=r$ use $c=1/\sqrt2$ and butterflies E to form $B+Z,Z-B$. At general angles define

```math
c=\max(\alpha,\beta),\qquad t=\min(\alpha,\beta)/c,\qquad
R(x,y)=
\begin{cases}
(x+ty,y-tx)&2k \lt r,\\
(y+tx,-x+ty)&2k \gt r.
\end{cases}
```

For $P=(\alpha B+\beta Z)/c, Q=(-\beta B+\alpha Z)/c$, we have

$$
 R(B_R,-C_I)=(P_R,Q_R),\qquad R(C_R,-B_I)=(Q_I,-P_I).
$$

Subscripts $R,I$ denote real and imaginary parts. The second rotation swaps the roles of the components and outputs. Both rotations now take their first input from the real H and their second from the imaginary H. They share the coefficient $t$ and orientation. For E, the sums and differences of $(B_R,-C_I)$ and $(C_R,B_I)$ give $(P_R,-Q_R)$ and $(P_I,Q_I)$ respectively. The final butterflies compute $A_k\pm cP,A_{k+r}\pm cQ$, absorbing signs at the point of use.

## Fusing both sides of a stage

Recall the identity from the [base construction](BASE-CASES.md). Write the lower butterflies as $A_h=X+(-1)^h aY, B_l=Z+(-1)^l bW$. Each upper butterfly takes a different output from each lower butterfly. Retain $A_h,B_l$ so that they feed different upper butterflies. After factoring out overall signs, their primary outputs are $p=A_h+\sigma cB_{1-l}, q=A_{1-h}+\tau c B_l$. For $\epsilon=\pm1$, set $z=A_h+\epsilon cB_l$. Then

```math
p=\begin{cases}
z+2\sigma c Z&\sigma\ne\epsilon,\\
z-2\sigma c(-1)^l bW&\sigma=\epsilon,
\end{cases}
\quad
q=\begin{cases}
2X-z&\tau\ne\epsilon,\\
z-2(-1)^h aY&\tau=\epsilon.
\end{cases}
```

Expansion verifies each case. We omit two lower outputs and add one shared value $z$. If the other upper output is needed, a retained input gives it in one operation as $2x-p$ or $p-2s c y$. A subsequent fusion can omit this output too. Each fusion still introduces one intermediate and removes two distinct lower outputs. Each node participates in at most one fusion as a lower node and at most one as an upper node.

Suppose a preceding fusion leaves only one of $X,Y$ and one of $Z,W$ available. Let $d_a,d_b$ each be 1 if only the second input survives and 0 if only the first survives. The two cases above admit the same $\epsilon$ exactly when

$$d_a\oplus d_b=[\sigma\ne\tau].$$

If either side retains both inputs, it can match the other side.

### Secondary outputs at general angles

Write the primary output as $p=\eta x+ty$ and the secondary as $s=y-\eta tx$. In the first angular range $\eta=1$ and the first output is primary. In the second $\eta=-1$ and the second output is primary. Restore the overall sign of $p$ here.

$$
ts=p-\eta(1+t^2)x,\qquad s/t=-p+(t+1/t)y.
$$

Use the left identity if $x$ is available and the right if $y$ is available. Either costs one operation and $0<t<1$. When the wire carries $\gamma s$, change the second-input coefficient of the following U or V to $c/\gamma$. **If that U or V is also a lower node in a fusion with its parent's H**, corrections such as $2a,2cb$ must use the updated physical coefficient. The [implementation](bridge.py) writes the reference circuit first, then updates the cell coefficient in place during a single emission pass. Only U and V consume rotation outputs, so no scale factor survives at the final outputs.

## Compatible orientations at every length

Write each fusion as $(a,b;u,v)$. Orientation $q=0$ sends the retained output of $a$ to $u$, and $q=1$ sends it to $v$. The retained output of $b$ goes the other way. The [fixed lookup table](rules.py) takes six bits, from least to most significant. They indicate whether $a$ is imaginary, whether $u$ and $v$ respectively serve as the next $b$, whether $a$ is W, whether $u$ is H, and whether $b$ is E. Addresses 0, 1, 8, 11, 14, 32 and 38 return 1. All others, including unseen cases, return 0. The following rows occur in the large recursive merges.

| Lower → upper | $q$ | Compatibility condition |
|---|---:|---|
| U,U or V,V → H,H | 0 | Every row with H at $u$ returns 0 |
| H,H → R,R | 1 | $a$ is real and the rotations have no outgoing fusion |
| H,H → E,E | 0 | Both E nodes serve as the next $b$ |
| V,E → U,V | Real 1, imaginary 0 | Both upper nodes have the same next role |

The induction step for $j\ge6$ has four parts.

1. The two length-$r$ odd branches use identical circuits and produce frequency pairs $k,k+r/2$ in the same order. Fuse matching U or V nodes into H,H. Both lower nodes are constrained only when the same VEUV fusion precedes them in both branches. Their $d$ bits agree because the VEUV orientation is independent of whether its outputs next serve as $a$ or $b$, and the internal roles match. When both H nodes feed general-angle rotations, both select the difference as primary, so $\sigma=\tau$. For the pair $0,r/2$, the H at zero can choose either primary output.
2. Use those H nodes as the lower pair for the two R or E nodes at the same frequency. The preceding orientations are both zero and the frequency ports match, giving $d_a=d_b$. General-angle rotations have matching coefficients, orientations and input signs. For E the second-input signs differ. The following VEUV orientations reverse between real and imaginary lanes, reversing the selected primary outputs and canceling the sign difference.
3. At $k=r/2$, U and V take inputs from the even branch's $V(0)$ and from E. Both inputs of $V(0)$ are available, so either primary-output choice admits a correction. At the root the final U,V are free. In an even branch only $V(0)$ participates in VEUV. In an odd branch all final butterflies feed H,H. In every case the two upper nodes of VEUV have the same next role. General-angle rotations impose no backward constraint from U,V.
4. The same connections work at the base cases. At lengths 16 and 32, the only final U,V already fused as upper nodes belong to VEUV at $k=n/8$. Their internal rules work unchanged at the root or in either type of branch. The finite base wiring can be checked exhaustively. Both [matrix comparisons](results/matrix.csv) and [local proofs](results/counts.csv) cover $m\le7$, including 16 and 32 as odd branches. Internal cells of size at most 8 never connect directly to arbitrarily large parents.

## Small cases

The cases $m=1,2$ cost 4 and 16 operations. At $m=3$, fuse the two length-2 odd branches with H, cross the real and imaginary lanes between H and E, then fuse VEUV for a total of 47. For $m=4,5$ the odd side uses the earlier $H_2\otimes F_{n/4}$ construction. The even branches cost 47 and 127 respectively.

Only at length 32, reorder the odd frequencies of the odd-side $F_8$. Instead of forming $x\pm y$ and $z\pm w$ first, set $c=1/\sqrt2$ and form $M_\pm=x\pm cz,L_\pm=y\pm cw$. Then $(Y_1,Y_7)=M_+\pm L_+$ and $(Y_5,Y_3)=M_-\pm L_-$. See the [four frequency identities](walsh/README.md). Complementary angles now come from the same butterflies. Each of the pairs 1 and 7, 3 and 5 saves one operation per lane, four in total. The fixed ports also determine the order of the two virtually retained inputs of the 8-point Walsh subcircuit.

| $n$ | Unfused reference | Fusions | Extra savings from 8-point blocks | $T_m$ | Adds/subtracts | Non-unit FMAs |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 52 | 5 | 0 | 47 | 29 | 18 |
| 16 | 144 | 17 | 0 | 127 | 53 | 74 |
| 32 | 372 | 47 | 2 | 323 | 105 | 218 |

## Recurrence and conventional FLOPs

For $j\ge6$, H costs $4r$, rotations and E cost $4(r-1)$, and U,V cost $8r$. The unfused merge costs $4n-4$. Each odd branch ends in $r$ scalar butterflies. Matching them across branches through H yields $r$ fusions. After H there are $r-2$ general-angle fusions and one E fusion. Two more come from VEUV. The saving is $r+(r-1)+2=n/2+1$. Even when successive fusions share a stage, each removes a distinct pair of outputs.

$$
 T_j=T_{j-1}+2T_{j-2}+7n/2-5,\qquad T_4=127,\quad T_5=323.
$$

Substituting $T_j=(a j+b)2^j+d+e(-1)^j$ gives $3a/2=7/2$ and $-2d=-5$. Applying the initial conditions gives, for $m\ge4$,

$$\boxed{T_m=\left(\frac73m-\frac{233}{144}\right)N+\frac52+\frac{19}{18}(-1)^m.}$$

Let $A_j$ count additions and subtractions alone. Omitting the opposite outputs of the two odd branches at $k=0$ saves eight additions or subtractions across U,V. Each of the $r$ fusions before H introduces one central sum, and E after H introduces one more. The merge at $k=0$ adds eight, while VEUV removes two opposite outputs from the even branch's $V(0)$.

General-angle corrections and the remaining recoveries use non-unit coefficients. For example, if $2t=1$, twice the real part of $\exp(2i\theta)$ would be rational but nonintegral, impossible for a sum of roots of unity. The angles required for $2\min(\alpha,\beta)=1$ do not occur on a power-of-two grid. If $c/t=1$, then $s=\min(\alpha,\beta)$ satisfies $s^2+s-1=0$, whose other root is below $-1$. All algebraic conjugates of such a sine are cosines in $[-1,1]$, ruling this out. We also use $c/t>1/2$, $1+t^2>1$ and $t+1/t>1$. Hence

$$
 A_j=A_{j-1}+2A_{j-2}+n/4-1,\quad A_4=53,\quad A_5=105.
$$

Solving gives $A_m=((24m+359)N+72+280(-1)^m)/144$. The number of non-unit FMAs is $T_m-A_m$. Counting each FMA as two FLOPs gives

$$\boxed{2T_m-A_m=\left(\frac92m-\frac{275}{48}\right)N+\frac92+\frac16(-1)^m.}$$

This count does not imply an improvement over FFTs optimized for conventional FLOPs. The derivations are independent of the symbolic verifier's scoring routine.
