# A stronger determinant criterion for both orbit labels

**Lean proof.** For every binary $m\times N$ matrix $H$ with $N>0$, if

$$
 H= Z + D G + E,\qquad 0\ne D\in 2\mathbb Z,\qquad
 G,DZ\in\mathbb Z^{m\times N},\qquad
 16\,\mathrm{rank}_{\mathbb R}(Z)\le N,\qquad
 (16\|E\|_F^2)^7\le N^6 ,
$$

then the columns of $H$ are dependent modulo 2. Put $D=2^q$. The last condition says $\eta=\|E\|_F\le N^{3/7}/4$. Every $q\ge 1$ works if $b\le q$. In particular the [original test](../rigidity/hankel-precision.md) with $N^{1/3}/2$ implies this test from $N=2048$ on. The gain in the sufficient exponent is $2/21$.

[Full Lean statement](../lean/ATG/MixedError.lean) · [Divisibility](../lean/ATG/DetDivisible.lean) · [Volume](../lean/ATG/DetVolume.lean) · [Integral grid](../lean/ATG/IntegralError.lean) · [Axiom report](../lean/axioms.txt) · [Structured report](handoffs/volume.json)

The underlying idea is the determinant expansion in [ATG, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L516). Our determinant lane used the **sum of the low terms** to spend the denominator only on the rows that use $Z$. The proof here scales selected rows and takes the arithmetic-geometric mean of Gram eigenvalues to get an explicit constant. It does not require a bound on the magnitude of $G$.

## Why the low terms have absolute sum at least one

Assume independence modulo 2. Take $N$ rows giving an odd determinant. Restrictions preserve the arithmetic conditions, the rank upper bound and the energy upper bound. Work on this square and put $U=Z+DG=H-E$. Expand its target determinant by choosing $U$ on a set $S$ of rows, $E$ elsewhere. Call the resulting determinant $d_S$. Fix $J\ge 2r$ for $r=\mathrm{rank}\,Z$.

For $|S|>J$, expand again using $U=Z+DG$ and $E=-Z+(H-DG)$. Any nonzero term takes signed $Z$ on a set $R$ of at most $r$ rows, by linear independence of the rows of a nonsingular matrix. It takes $DG$ on $S\setminus R$ and integral rows elsewhere. Clearing $D$ on $R$ and factoring $D$ from $S\setminus R$ leaves a determinant of integers times

$$
 D^{|S\setminus R|-|R|},\qquad |S\setminus R|-|R|\ge |S|-2r>0.
$$

This term is an even integer. Hence $\sum_{|S|\le J}d_S$ is an odd integer. The individual low terms can be nonintegral. This argument charges a row from $-Z$ in $E$ to the **same rank budget** as a row from $Z$ in $U$.

## Why the low sum would have absolute value below one

Let $T\ge1$. In each low determinant, multiply the $E$ rows by $T$. This multiplies its absolute value by at least $T^{N-J}$. The trace of the Gram matrix of the scaled square is bounded by

$$
 \|U\|_F^2+T^2\|E\|_F^2\le 2N^2+(T^2+2)\eta^2 .
$$

The determinant squared equals the product of the nonnegative Gram eigenvalues. Their arithmetic mean bounds their geometric mean. There are at most $2^N$ low terms. Thus the exact sufficient inequality is

$$
 \boxed{\quad 4^N\left(\frac{2N^2+(T^2+2)\eta^2}{N}\right)^N <
 T^{2(N-J)} .\quad}
$$

For the claimed budget take $J=2r\le N/8$, $t=N^{1/7}$, $T=8t^4$. Then $\eta^2\le t^6/16$ and the trace bound is at most $7N^2$. The left side is at most $(28N)^N$. Raising to the fourth power uses $28^4<8^7$ and $7N\le 8(N-J)$ to prove the strict inequality. This contradicts the odd volume. The code uses only integer powers in the final hypotheses.

## A better criterion when the residual is integral

If the residual has grid $1/d$ with integer $d\ge1$, then

$$
 r+d^2\eta^2<N
$$

suffices as well. All but at most $d^2\eta^2$ columns have zero residual. In such a column, $Z$ is integral and reduces to the target modulo 2. If those columns were independent modulo 2, lift a binary left inverse to the integers. Its product with the integral columns has odd determinant, hence the columns are independent over the rationals. This exceeds $r$. The [Lean proof](../lean/ATG/IntegralError.lean) uses rational rank for this grid test. Taking $d=1$ in the copied-column construction permits **any $\eta<\sqrt{N-r}$**. No power of $N$ beyond $1/2$ works for general integral matrices. The identity with $r$ diagonal entries retained has exactly $\eta^2=N-r$ and full rank.

## Consequences and deficit

Use $m=X$, $N=\lfloor X/32\rfloor$. For any unbounded sequence with $L\ge3X$ the mixed test on the exit-or-reach-1 labels would imply **noNontrivialCycle**. A fixed extra cycle fits into every sufficiently large cap. The mixed test on the stay-in-box labels, with the caps chosen separately, would imply **noDivergentOrbit**. A fixed unbounded orbit exits every finite cap. In each case the resulting defect forces agreement with 1 on a growing prefix by [Hankel propagation](../lean/ATG/Targets.lean). The [high-cap cycle implication](../lean/ATG/MixedError.lean) is checked separately.

The rank budget holds for [copying columns](anchors.md) and its integral threshold is the stronger one. Its proved error $O(N/(\log X)^{1/4})$ still exceeds that budget. This proof increases the error a successful construction can spend. It provides no estimate on the frequency with which actual orbit labels disagree.
