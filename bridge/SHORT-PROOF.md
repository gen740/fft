# Where the coefficient 7/3 comes from

A parent FFT can use one output of each of two child butterflies and skip their opposite outputs. The choice also lets the next rotation share a temporary. Here is a simple construction with that property at every level. It gives **22,814 operations at 1,024 points**. The [full construction](PROOF.md) improves this to **22,240** with the same leading term.

Count each real add, subtract, multiply or fused multiply-add as one operation. A gate may use signed operands. Only input-independent constants are precomputed. We return the positive-exponent complex DFT, unnormalized and in natural order.

## The merge

Let $n=4r$ with $n$ a power of two, $n\ge8$. Compute three DFTs on the subsequences with indices $2j$, $4j+1$ and $4j-1$ modulo $n$. Call them $E,D,G$, of lengths $2r,r,r$. For $0\le k<r$, write

```math
B=D_k+G_k,\quad C=D_k-G_k,\qquad
(\alpha,\beta)=(\cos(2\pi k/n),\sin(2\pi k/n)).
```

The odd terms have phases $e^{\pm 2\pi i k/n}$. Increasing $k$ by $r$ multiplies these phases by $\pm i$, giving the [conjugate-pair merge](https://arxiv.org/abs/2211.06459) in the form

```math
\begin{aligned}
P&=\alpha B+i\beta C, & (X_k,X_{k+2r})&=(E_k+P,E_k-P),\\
Q&=-\beta B+i\alpha C, & (X_{k+r},X_{k+3r})&=(E_{k+r}+Q,E_{k+r}-Q).
\end{aligned}
```

## 1. Keep opposite sides of the two children

Each child ends in pairs $U\pm V$ at frequencies half its length apart. This holds for the two- and four-point bases and for both output pairs above. It holds **per real coordinate**. A contribution $V$ can be one wire times a known constant, possibly different for each coordinate.

For $0\le j<r/2$ put $j'=j+r/2$. In one real coordinate, keep $D_j=U_D+V_D$ and $G_{j'}=U_G-V_G$. Skip $D_{j'}$ and $G_j$. The two sums share a temporary and cost three gates in total.

```math
S=D_j+G_{j'},\qquad B_j=S+2V_G,\qquad B_{j'}=S-2V_D.
```

Fold any scale of $V$ into the factor 2. Use the same choice in both coordinates. At each frequency $k$, let $K$ be the complex output we kept.

- For $0 \le k \lt r/2$, we kept $K=D_k$. Set $\epsilon=-1$.
- For $r/2 \le k \lt r$, we kept $K=G_k$. Set $\epsilon=+1$.

In both cases the difference is

```math
C=\epsilon(B-2K).
```

## 2. Compute both rotations in five more gates

At $k=0$, use two gates to recover $C$, then $P=B$ and $Q=iC$. Otherwise let $h=\max(\alpha,\beta)$, $t=\min(\alpha,\beta)/h$ and $\eta=+1$ if $\alpha\ge\beta$, $-1$ otherwise. Now $0<t\le1$, including $t=1$ at the equal angle.

Write $B=a+ib$, $C=c+id$ and $K=x+iy$. We need no wires for $c,d$. Compute

```math
\begin{aligned}
z &= \eta a-\epsilon t b,\\
p &= z+2\epsilon t y, & q &= \epsilon z-2\eta\epsilon x,\\
u &= p-\eta(1+t^2)a, & v &= q+(t+1/t)b .
\end{aligned}
```

The shared value $z$ works because $c=\epsilon(a-2x)$ and $d=\epsilon(b-2y)$. Substitution gives $p=\eta a-td$, $q=\eta c-tb$, $u/t=-d-\eta ta$ and $tv=b+\eta tc$. Hence

```math
(P,Q)=\begin{cases}
h\,(p+i t v,\ u/t+i q)&\eta=+1,\\
h\,(u/t-i q,\ p-i t v)&\eta=-1.
\end{cases}
```

Each coordinate is one signed wire times a constant. The final $E\pm P$ and $E\pm Q$ use eight scalar gates, absorbing $h$, $ht$ or $h/t$ into the multipliers. The same paired-output property is ready for the next parent. The root emits both sides of every pair at full scale.

## Count

Charge the children as complete DFTs. Step 1 processes $r/2$ frequency pairs in each of two real coordinates. Each pair skips two child gates and adds three, giving a total increase of $r$. Step 2 costs $2+5(r-1)$. The final butterflies cost $8r$. The total increment is $14r-3=7n/2-3$.

With $n=2^m$, $L_1=4$ and $L_2=16$, this gives

```math
L_m=L_{m-1}+2L_{m-2}+\tfrac72 n-3
=\left(\tfrac73m-\tfrac{19}{18}\right)n+\tfrac32+\tfrac1{18}(-1)^m
\quad(m\ge3).
```

Indeed $mn$ minus its two recursive contributions is $3n/2$, so the coefficient is $(7/2)/(3/2)=7/3$. The [full proof](PROOF.md) saves two further gates per large merge and uses better small transforms.

Run `python3 -B proof_steps.py` to check the local algebra symbolically and the count by recurrence. The [mixed-length implementation](appendix/experiment.py) uses this simpler recursion in `DAG.deep` with the guard disabled. These identities concern exact arithmetic. Small $t$ can amplify rounding errors in the $u/t$ path.

---

## Refinement for the finite counts

The large merges in the main construction cost $7n/2-5$. Here is an alternative way to see how the extra two savings can persist through the recursion. It gives a construction with the same counts. The [full proof](PROOF.md) describes the specific orientation rule in the generator.

**Which output to retain.** Have the parent request a common sign $\delta$ for the whole final layer of an odd child. For each scalar pair keep $Y_\delta$. The other side must be obtainable in one final gate

```math
Y_{-\delta}=\sigma Y_\delta+R,
\qquad \sigma\in\{+1,-1\},
```

where $R$ is a scaled wire available even after all unwanted sides are pruned. The sign $\sigma$ must be the same for corresponding pairs in both children, regardless of the requested side. For $U\pm V$ we can use either $\sigma=+1,R=-2\delta V$ or $\sigma=-1,R=2U$. At ordinary pairs retain access to both $U,V$ and use $\sigma=+1$.

Step 1 still takes three gates. For children keeping $D_j$ and $G_{j'}$, respectively, take

```math
S=D_j+\sigma G_{j'},\qquad B_j=S+R_G,\qquad B_{j'}=\sigma S+R_D.
```

**The equal angle.** At $k=r/2$ we have $t=1$, $h=1/\sqrt2$, $\eta=+1$. In Step 2, $u=p-2a$ and $v=q+2b$. The two even outputs $E_k,E_{k+r}$ are a pair at indices $r/2,3r/2$ of the length-$2r$ child. They come from its *zero-angle* merge, with both operands available. In each real coordinate write this pair as $E_0'=U+V$, $E_1'=U-V$. Use $Y^P_\delta=E_0'+\delta P$ and $Y^Q_\delta=E_1'+\delta Q$ coordinatewise, taking the same $\delta$ for both pairs. Each odd child is asked for one common sign throughout its final layer, so this suffices.

**Real coordinate.** Here $P_R=hp$ and $Q_R=h(p-2a)$. Keep $E_1'$ and $p$, skipping $E_0'$ and $u$. Compute

```math
w=E_1'+\delta hp,\qquad Y^P_\delta=w+2V,\qquad Y^Q_\delta=w-2\delta ha.
```

The opposite sides are $Y^P_\delta-2\delta hp$ and $2E_1'-Y^Q_\delta$.

**Imaginary coordinate.** Here $P_I=h(q+2b)$ and $Q_I=hq$. Keep $E_0'$ and $q$, skipping $E_1'$ and $v$. Compute

```math
w=E_0'+\delta hq,\qquad Y^P_\delta=w+2\delta hb,\qquad Y^Q_\delta=w-2V.
```

The opposite sides are $2E_0'-Y^P_\delta$ and $Y^Q_\delta-2\delta hq$.

Each coordinate skips two gates and adds one $w$. The opposite-side signs $(\sigma_P,\sigma_Q)$ are $(+1,-1)$ for real and $(-1,+1)$ for imaginary, independent of $\delta$. All other pairs, including the zero-angle pair required by a future parent, retain their ordinary form. This closes the induction. The root always computes both sides.

**Starting the induction.** The 16- and 32-point circuits use separate finite constructions costing 127 and 323. Run `python3 -B proof_steps.py --bases` here to generate and verify both choices of retained side at each size. The check also inspects the emitted gates to confirm the sign pattern, that no omitted output is used, and that the zero-angle pair is ordinary. Thus for $m\ge6$ the refined recurrence is

```math
T_m=T_{m-1}+2T_{m-2}+\tfrac72 n-5,\qquad
T_m=\left(\tfrac73m-\tfrac{233}{144}\right)n+\tfrac52+\tfrac{19}{18}(-1)^m .
```
