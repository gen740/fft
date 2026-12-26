# Base construction and fusion of adjacent butterflies

## Saving one instruction across two stages

Work with one real wire at a time. The two lower butterflies $a,b$ have outputs

$$A_r=X+(-1)^r aY,\quad B_q=Z+(-1)^q bW,\qquad r,q\in\{0,1\}$$

Here $a,b$ also denote their coefficients. The upper butterflies $u,v$ take $A_0,B_0$ and $A_1,B_1$ respectively and form sums and differences with known input signs. Keep one output from each lower butterfly so they reach different upper butterflies. One upper butterfly $i$ receives $A_r$ and the other $j$ receives $B_q$. Including signs, the primary outputs we want are

$$P_i=h(A_r+\sigma c B_{1-q}),\qquad
P_j=k(A_{1-r}+\tau c B_q),\quad h,k,\sigma,\tau\in\{1,-1\}.$$

Form $z=A_r+\epsilon c B_q$. Fold $h,k$ into the FMAs.

$$
P_i/h=
\begin{cases}
z+2\sigma c Z &\sigma\ne\epsilon,\\
z-2\sigma c(-1)^q b W &\sigma=\epsilon,
\end{cases}\qquad
P_j/k=
\begin{cases}
2X-z &\tau\ne\epsilon,\\
z-2(-1)^r aY &\tau=\epsilon.
\end{cases}
$$

The primary outputs take two instructions and $z$ takes one. If the other upper output is needed, use the directly available term to recover it from $P=x+s c y$ as $2x-P$ or $P-2s c y$ in one instruction. Computing both outputs at each butterfly costs eight instructions. Omitting two lower outputs and introducing one intermediate brings this down to seven. If the upper pair also serves as the lower pair of another fusion, the savings add because each butterfly belongs to at most one pair in each role.

When a lower node was an upper node in the preceding fusion, only one of $X,Y$ remains directly available. Set $d_a=0$ if $X$ remains and 1 if $Y$ remains. Define $d_b$ similarly for $Z,W$. When both sides are constrained, a common $\epsilon$ exists if and only if

$$d_a\mathbin{\oplus}d_b=[\sigma\ne\tau].$$

If either side is free, a choice always exists. When both upper outputs are required, changing which is primary can adjust the right-hand side. If constraints conflict, drop that fusion. Both lower outputs then become available, relaxing the next constraint without introducing another violation.

### Special angles

With $t=\tan(\pi/8)$ the rotations in the two angular ranges are

$$
(x+t y,\ y-t x),\qquad (y+t x,\ -x+t y).
$$

Choose the first output of the first rotation and the second output of the second. Both primary outputs have the form $P=\eta x+t y$, with $\eta=\pm1$. The shared $t$ lets us apply the same identity. For the secondary output $S=y-\eta t x$, compute $t S=P-\eta(1+t^2)x$ if $x$ is available, or $S/t=-P+(t+1/t)y$ if $y$ is available. Either takes one instruction. The next node always consumes this value as its weighted second input, so multiply its coefficient by $1/t$ or $t$ respectively. Fixing the primary outputs leaves a parity constraint even at the end of a chain.

## Fusion sites and proof for all lengths

The [generator](diamond.py) starts from the [base construction](BASE-CASES.md) with ordinary Walsh butterflies restored at the leaves. Split $H_g\otimes F_n$ into subproblems $(g,n/2)$ and $(2g,n/4)$. For $n\le 2$ the leaf is $H_{gn}$. At a merge set $r=n/4$, denote the two odd-side results by $B,C$, and set $Z=iC$. For $k=0$ take $(P,Q)=(B,Z)$. For $2k=r$ take $(P,Q)=(B+Z,Z-B)$ and label these butterflies E. Label other rotations R. U combines even frequency $k$ with $P$, and V combines $k+r$ with $Q$. W denotes a Walsh butterfly. Each four-letter label lists lower nodes $a,b$ followed by upper nodes $u,v$.

| Pattern | Location | Fusions |
|---|---|---:|
| WWWW | Each length-$2^d$ leaf, per lane | $(d-1)2^d/4$ |
| VEUV | $k=n/8$ at merges with $n\ge8$ | $2g$ |
| WWUU and WWVV | $n=4,g\ge2$, pairing outputs of the last leaf axis | $2g$ total |
| WWEE | $n=8,g\ge2$, odd-side pair at frequency 1 | $g$ |
| VVRR | $n\ge16$, $k=n/16,3n/16$, fed by two odd-side $V(0)$ nodes | $2g$ |

For VEUV the even-side $V(0)$ produces frequencies $n/8,3n/8$. For VVRR the odd-side $V(0)$ produces $n/16,3n/16$. No pair of wires serves as the lower pair twice. The U,V nodes after VVRR consume the scaled secondary outputs and never serve as lower nodes in another fusion in this table.

### Checking the learned rule

Within a pair, $q_D=0$ sends the primary output of $a$ to $u$ and that of $b$ to $v$. A 1 reverses the assignments. Set $S_u=1$ when $u$ serves as lower node $b$ in the next fusion, and 0 otherwise, including when there is no next fusion. Define $S_v$ likewise. $I_b,I_v$ indicate imaginary output lanes. In the rotation variant only the following rows give $q_D=1$. The sum/difference variant omits the last row.

| $S_u$ | $S_v$ | $I_b$ | $I_v$ |
|---:|---:|---:|---:|
|0|1|0|0|
|1|1|1|0|
|0|0|1|0|

If a lower node was $u$ in the preceding fusion, its retained input index $d$ equals that fusion's $q_D$. For $v$ it is the complement. If an upper node becomes a lower node, its retained output index is the next $q_D$ XOR its role $S$. In the standard construction output 0 feeds $u$ and output 1 feeds $v$. Substituting the rule gives the following cases.

* **Inside WWWW.** Process Walsh axes in increasing order from 0. For axes $l,l+1$, the same bit at position $l-1$ determines both lower input ports. In the preceding pairs, the same bit at position $l+1$ determines both next roles. The lanes agree and the rule returns 0, so $d_a=d_b$. For $l=0$ there is no preceding constraint. If another Walsh axis follows, the same bit at $l+2$ determines both roles and the next two $q_D$ values agree. The only possible exception occurs when the next pair ends a three-axis leaf feeding E, where $l=0$.
* **WWWW followed by WWUU or WWVV.** For $l\ge1$ the frequency bit is the same for both nodes, either 0 or 1, so the next roles agree. WWUU has $q_D=0$. In the rotation variant WWVV has $q_D=1$ for a real lane with matching next roles. The roles differ only in a two-axis leaf feeding VVRR at $n=16,g=1$, whose WWWW has $l=0$. Thus for $l\ge1$ the next two bits agree.
* **WWWW followed by WWEE.** Leaf bit 0 selects frequency, bit 1 selects B or C, and higher bits index parallel copies. Only frequency 1 needs E. The upper roles in the last WWWW differ only for three axes with $l=1$, where the real lane has $q_D=1$. The next two WWEE pairs then use different lanes. Both upper nodes of WWEE serve as $b$ in VEUV, so $S_u=S_v=1$. Forming $iC$ swaps lanes for lower node $b$ relative to the upper lane, so only real-lane WWEE has $q_D=1$. This cancels the role difference. For four or more axes the roles and lanes agree on both sides. Thus the final WWWW satisfies the condition. In WWEE itself the lower input ports differ only for three axes, and the preceding WWWW lane difference cancels this. Both upper nodes serve on the same side of VEUV and both $iC$ signs agree.
* **WWUU and WWVV.** Lower nodes receive matching leaf ports and the preceding WWWW roles agree within each pair, giving $d_a=d_b$. Even when one upper input is $iC$, the two signs agree. WWUU can choose either primary output. When WWVV feeds VEUV, both nodes serve as $a$. When it feeds VVRR with $g\ge2$, both are B or both are C. Only for $g=1$ do they split between B and C. The lower lanes in the next two VVRR pairs are reversed, so the third row of the rotation rule flips the next two bits relative to each other. The upper primary orientations therefore agree.
* **VVRR and VEUV.** The sign difference bit for VVRR is 1. Both lower nodes have preceding fusions only for $n=16$. At $g=1$ the WWVV above splits into B and C with $q_D=0$, giving $d_a\ne d_b$. At $g\ge2$ the two WWVV pairs have matching ports and opposite lanes. Rows two and three give $q_D=1$ only on the real lane, again yielding $d_a\ne d_b$. Finally VEUV has no following fusion, so its primary orientations are free.

All candidates can therefore be used simultaneously. Without rotation fusion, VVRR disappears and the WWVV outputs either both feed VEUV or both terminate. The third row is then unnecessary.

### Total cost

Using all leaf WWWW fusions gives the Walsh leaf cost $(3d+1)2^d/4$. Removing the special hand-designed 19-operation $H_8$ gives a total complex cost of $(5m-3)N/2+2$. See the [leaf count](BASE-CASES.md).

Weighting nodes by their parallel multiplicity, the number at a size exponent reduced by $h$ is $A_0=1,A_1=1,A_h=A_{h-1}+2A_{h-2}=(2^{h+1}+(-1)^h)/3$. Write $e=(-1)^m$.

* VEUV contributes $2\sum_{h=0}^{m-3}A_h=(N-e-3)/3$.
* WWUU and WWVV contribute $2(A_{m-2}-1)=(N+2e-6)/3$.
* WWEE contributes $A_{m-3}-1=(N/4-e-3)/3$.

Subtracting their combined $3N/4-4$ gives $D_m$. Subtracting another $2\sum_{h=0}^{m-4}A_h=(N/2+e-3)/3$ for VVRR gives $R_m$.

## Retaining two pairs in an 8-point block

In the [19-instruction circuit](fused.py), write the initial sums and differences as

$$
l=z_4-z_2,\quad b=z_3+z_5,\quad c=z_0+z_6,\quad d=z_7-z_1,\quad
e=b+c,\quad h=l+d
$$

For $y=H_8 z$, we have $y_7=2e-y_0$ and $y_3=y_4+2h$. Forming $y_0,y_4$ and omitting $y_7,y_3$ costs 17 instructions including the other four outputs. Ordinary two-stage fusion costs 20 for all eight outputs or 18 with the same two omitted. The next stage also needs one of the preceding inputs for each omitted output. These are already available as $e$ or $\pm h$.

The ordinary last layer pairs rows whose indices differ by 4. Treat indices as bit vectors and call the desired primary outputs $u,v$. Choose an invertible binary linear map $T$ with $T(4)=7$ and $T(u\oplus v)=4$, mapping a third basis vector to 1. Set $z_i=(-1)^{\langle Tu,i\rangle}x_{T^\top i}$. Transform row $j$ then equals $y_{T(j\oplus u)}$. The two primary pairs map to $(0,7)$ and $(4,3)$. Absorb input signs into the first additions and subtractions. The original first input is $e$ and the second is $\pm h$, whose sign also folds into the arithmetic.

In the complex case only two pairs are needed when an 8-point merge has parallel multiplicity 2 and uses $H_8$ on its odd side. Frequency 1 feeds E, where $iC$ crosses the lanes. Reverse the pair assignment to $u,v$ in the imaginary lane. Both inputs of E then retain the same kind of value, satisfying the parity condition without changing the primary orientations of the following VEUV. A path reducing the size exponent by $m-3$ must choose the odd branch exactly once. There are $\max(0,m-4)$ such paths, saving $2\max(0,m-4)$ instructions across both lanes.
