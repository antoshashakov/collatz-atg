# Arithmetic volume with a residual matrix

**Paper theorems.** The rank obstruction on the [actual overlapping columns](../rigidity/hankel-windows.md) has two stronger consequences for simultaneous approximations. A common denominator of all minors gives a trace bound. For large denominators one can instead truncate a determinant **before taking absolute values**. In particular the old $N^{1/3}/2$ test at rank $N/16$ can be replaced by $5N^{3/7}/8$, with only $q\ge1$ and $b\le q$. Neither test reaches the error in the [current column construction](../research/anchors.md). The [controls](volume-controls.md) explain two different limitations.

[Previous threshold](../rigidity/hankel-precision.md) · [Stronger bound at fixed precision](two-kernels.md) · [Exact replay](volume.py) · [Results](volume.json) · [Trace report](handoffs/volume-trace.json) · [Truncation report](handoffs/volume-truncation.json)

## 1. Hypotheses and arithmetic cost

Take an integral $m$ by $N$ matrix $H$ of full column rank modulo 2, and write

$$
 H=Z+G+E,\qquad
 \operatorname{rank}_{\mathbb Q} Z\le r<N,\qquad
 G\in 2^q\mathbb Z^{m\times N},\quad q\ge1,\qquad
 \|E\|_F=\eta .
$$

Use a positive integer $C=2^\beta D$, with $D$ odd, such that **every square minor of $Z$**, of every size, becomes integral on multiplying by $C$. A dyadic grid $2^b Z$ integral permits $C=2^{br}$. Better joint information is usable. For example if $Z=AB^{-1}F$ with integral factors, $B$ square invertible over $\mathbb Q$, one may take $C=|\det B|$ by complementary minors and Cauchy–Binet. Products of independent such matrices can have different charges from a single factorization. The [cyclic kernel test](cyclic-resolvent.md) exhibits a failure of a common denominator after shifting.

No bound on the real sizes of $Z$ and $G$ separately enters. On setting $U=Z+G=H-E$ the sum has controlled real size. In the other direction $H-G$ has full rational column rank since an odd $N$-minor stays odd. The two different sums matter.

[ATG, Theorem 2.1 and proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518) extracts an identity block from a shared-index product, measures the real error on a kernel and compares an archimedean minor bound with its forced divisibility. Such a block need not exist for $H$. Here integrality is applied both to the characteristic polynomial of a residual Gram matrix and to a sum of selected mixed determinants on an odd minor. These additional arguments are developed below.

## 2. A trace bound for modest denominators

Put $d=N-r$. Then

$$
 \boxed{\qquad \eta^2\ \ge\
 \max\{d-\log_2 C,\quad d C^{-2/d}\}.\qquad} \tag{1}
$$

Equivalently, $r+\log_2 C+\eta^2<N$ suffices for failure of full column rank modulo 2. This handles several finite places at once, even with $q=1$.

**Proof.** Write $k=\operatorname{rank} E$. The identity $E=(H-G)-Z$ gives $k\ge d$. Expand any minor of $E$ in columns and then by Laplace expansion along the selected $Z$ columns. Each term is an integer times a minor of $Z$, up to sign, so $C$ also clears all minors of $E$. Cauchy–Binet on the principal minors of $E^\top E$ shows that

$$
 C^2\det(tI-E^\top E)\in\mathbb Z[t].
$$

Remove the factors $t$ and $t-1$ with their full multiplicities. Monic division preserves integrality. Let $\lambda_i$ be the remaining roots, with repetitions. Each is positive. Evaluation at zero and one gives

$$
 \prod_i\lambda_i\ge C^{-2},\qquad
 \prod_i|1-\lambda_i|\ge C^{-2}.
$$

The first inequality and the arithmetic-geometric mean on all $k$ positive roots give $\eta^2\ge k C^{-2/k}\ge d C^{-2/d}$.

For the stronger small-cost estimate use

$$
 a=\tfrac1{4\ln 2}+\tfrac14,\qquad c=\tfrac1{4\ln 2}-\tfrac14,\qquad
 x\ \ge\ 1+a\ln x+c\ln|1-x|\quad (x>0,\ x\ne1).
$$

On $(0,1)$ the difference is strictly convex with value and derivative zero at $1/2$. On $(1,\infty)$ both logarithms are at most $x-1$ and $a+c<1$. Summation and restoration of the unit roots yield
$\eta^2\ge k-2(a+c)\ln C=k-\log_2 C$, proving (1).

This uses the classical auxiliary-polynomial idea in the trace problem. For context see [Smyth (1984)](https://doi.org/10.5802/aif.975) and [Orloski, Talebizadeh Sardari and Smith, §1.1, p. 2](https://arxiv.org/pdf/2401.03252#page=2). Our polynomial need not be monic after clearing denominators. Its two explicit evaluation costs replace the algebraic-integer norm assumptions.

### An elementary check on half-integral representatives

For $b=1$ a direct argument gives the same $\eta^2\ge N-2r$. Select a nonzero $k$-minor of $E$ and reorder it to have nonzero diagonal. Each integral diagonal position costs at least one squared unit. Restrict to the $n$ fractional diagonal positions in both rows and columns. On this submatrix $2E$ modulo 2 has ones on its diagonal and rank at most $r$, since it coincides with $-2Z$ modulo 2.

A square matrix over any field with nonzero diagonal and row support sizes $s_i$ has rank at least $\sum_i 1/s_i$. Choose a row of minimum support and delete the rows and columns indexed by that support. The chosen row is independent of lifts of a row basis of the remaining matrix, because it is nonzero and zero on all remaining columns. The deleted reciprocal sum is at most one. The remaining support sizes can only decrease. Induct. Hence the number $w$ of odd entries is at least $n^2/r$ for $r>0$, which implies $n\le r+w/4$. If $r=0$ there are no fractional positions. Counting the $k-n$ integral diagonal entries and the $w$ half-integral entries proves the claim.

For $q=b=1$ take $2Z=(1,1,2)^\top(1,1,2)$, $G_{33}=-2$ with other entries zero, and $2E$ the matrix with leading block $\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$ and zeros elsewhere. Then $H$ is binary with odd determinant, $N=3,r=1,\eta^2=1$. Direct sums with identity matrices assigned entirely to $E$ give equality at $r=N/16$ as well.

## 3. A truncated determinant at one finite place

Let

$$
 J=r+\lfloor\beta/q\rfloor,\qquad \theta=J/N .
$$

Assume $J<N$. Choose any $N$ rows giving an odd determinant of $H$. Restrict every matrix to those rows, using subscript $0$. Let $A\ge\|U_0\|_F$ and $B\ge\|E_0\|_F$. Then

$$
 \boxed{\quad D^{-1}\le \sum_{j=0}^{J}{N\choose j}
   (A/\sqrt N)^j (B/\sqrt N)^{N-j}.\quad} \tag{2}
$$

A zero raised to the zeroth power counts as one. An upper bound below $D^{-1}$ uniform in the selected rows proves a rank defect.

**Where the saving occurs.** Expand $\det(E_0+tU_0)=\sum_j p_j t^j$. Each $p_j$ is a sum of determinants selecting $j$ columns of $U_0$ and $N-j$ of $E_0$. Substitute $U=Z+G$ and $E=(H-G)-Z$ simultaneously. Terms selecting more than $r$ columns of $Z$ **in total** vanish. Each surviving term has at least $(j-r)_+$ columns of $G$, so Laplace expansion along the $Z$ columns yields

$$
 C p_j\in 2^{q(j-r)_+}\mathbb Z.
$$

For $j>J$ the number $D p_j$ is an even integer. Since $D\det H_0$ is odd, $D\sum_{j\le J}p_j$ is an odd integer. The individual low coefficients can have denominators. Lower bounding them separately loses the cancellation that clears those denominators in their sum.

**Archimedean estimate.** Write $u_i,e_i$ for the Euclidean column norms of $U_0,E_0$. Hadamard followed by Cauchy–Schwarz gives

$$
 |p_j|\le\sum_{|S|=j}\prod_{i\in S}u_i\prod_{i\notin S}e_i
 \le
 \left(\sum_{|S|=j}\prod_{i\in S}u_i^2\right)^{1/2}
 \left(\sum_{|T|=N-j}\prod_{i\in T}e_i^2\right)^{1/2}.
$$

For nonnegative $x_i$ of fixed sum the mean product over $j$ distinct indices is at most $(\sum x_i/N)^j$. Averaging the largest and smallest coordinates preserves the sum and can only increase the elementary symmetric polynomial, since dependence on those two is a nonnegative combination of $1$, their sum and their product. Iteration converges to the constant vector by the decrease in the sum of squares. This proves the needed special case of Maclaurin's inequality. Apply it twice to conclude (2).

### Uniform thresholds

For binary $H$ take $A=N+\eta,B=\eta$. For $0\le\theta\le1/2$, writing $h(x)=-x\ln x-(1-x)\ln(1-x)$ with the continuous endpoint convention, one has
$\sum_{j\le J}\binom Nj\le\exp(Nh(\theta))$. This follows by weighting the sum with $\theta^j(1-\theta)^{N-j}$, whose smallest value on that range occurs at $J$. Thus

$$
 \eta\ \ge\
 \frac{\exp(-h(\theta)/(1-\theta))}
 {D^{1/(N-J)}(1+\eta/N)^{\theta/(1-\theta)}}
 N^{(1-2\theta)/(2(1-\theta))}. \tag{3}
$$

One can use any larger integer cutoff below $N$ in (2). For $N\ge16$ a multiple of 16, $r\le N/16$, $b\le q$, and $D=1,\beta=br$, choose $J'=N/8$. If $\eta\le\sqrt N$, then $1+\eta/N\le5/4$. The constant in (3) is at least $(7/8)10^{-1/7}>5/8$, the last comparison following from $7^7>10\cdot5^7$. The same final strict bound holds if $\eta>\sqrt N$. Consequently

$$
 \boxed{\quad \eta\le(5/8) N^{3/7}\quad\Longrightarrow\quad
 \operatorname{rank}_{\mathbb F_2} H<N .\quad} \tag{4}
$$

At fixed $r/N=1/16$ with $\beta/q=o(N)$, $D=1$, (3) instead gives exponent $7/15-o(1)$. The direct estimate (1) frequently wins for small $b$. These are tests to combine by taking the strongest available lower bound, without a preliminary rank bound on $U$.

| Assumptions for $r\le N/16$ | Sufficient squared error | Required arithmetic input |
|---|---:|---|
| Integral $Z$ | $<15N/16$ | $q\ge1$ |
| $2Z$ integral | $<14N/16$ | $q\ge1$ |
| $2^4Z$ integral | $<11N/16$ | $q\ge1$ |
| General minor denominator $C$ | $<\max(d-\log_2 C,dC^{-2/d})$ | $q\ge1$ |
| $2^bZ$ integral, $b\le q$ | $\le25N^{6/7}/64$ | $q\ge1$, $16\mid N$ |
| [Earlier binary test](../rigidity/hankel-precision.md) | $\le N^{2/3}/4$ | $q\ge4\log_2 N+4$, $b\le q$ |

The first row is sharp even on binary unimodular matrices. The second is sharp in that class when $q=1$. The fifth has the best possible power for arbitrary binary full-rank matrices with these parameters, by the [tensor construction](volume-controls.md#3-a-sharp-power-for-general-binary-matrices). This last qualification is important for overlapping labels.

## 4. A gain from the actual shifts

Take $X=2^k$, $N=X/32$ and the same labels as [the column construction](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once). Replace each column after the first by its difference from the preceding original column. This is a unimodular change on the right, of operator norm at most two. It preserves full rank modulo 2 and the minor denominator by Cauchy–Binet. It preserves the divisibility of $G$. On an odd block of the resulting matrix, (2) applies with

$$
 B=2\eta,\quad A=\sqrt{N+(N-1)X(F_k(1)+2p_L)}+2\eta .
$$

The first column has at most $N$ ones in the selected block. Each other column is supported on at most $X(F_k(1)+2p_L)$ rows in the whole table by the balanced comparison and its cap correction. Here $F_k(1)$ is the fraction of adjacent pairs missing a balanced meeting by time $k$, and $p_L$ is the one-arm cap-crossing bound in the cited construction.

Under the [stated synchronization estimate and sources](../research/anchors.md#what-is-known-about-pairs), this gives $A=O(N/k^{1/4})$ when $\eta\le\sqrt N$ and $L\ge X\sqrt k$, or for the uncapped label. Thus with $b\le q$, $r\le N/16$ and $D=1$ a full-rank table must satisfy

$$
                 \eta\gg N^{3/7}k^{1/28}. \tag{5}
$$

Indeed use $J'=N/8$ in (2) and $A\ge B$. The gain is from the power $J'/(N-J')=1/7$. This asymptotic consequence uses an external manuscript estimate. The finite bound with the exact failure count does not. At $L=3X$ the cap term does not give the same logarithmic gain. For a larger cycle cap the same rank-defect implication follows by using that cap in the bounded periodic path argument of [the local theorem](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps).

## 5. Tensor products and simultaneous precision

If one replaces $H$ by $H^{\otimes t}$, a literal decomposition is

$$
 Z'=Z^{\otimes t},\qquad G'=U^{\otimes t}-Z^{\otimes t},
 \qquad E'=H^{\otimes t}-U^{\otimes t}.
$$

The rank budget is $r^t$. For the dyadic grid the denominator exponent becomes $tb$, while the guaranteed precision is only $q-(t-1)b$ from the terms containing exactly one $G$. The telescoping bound is
$\|E'\|_F\le t\eta(\|H\|_F+\eta)^{t-1}$. For $b=q$ the guaranteed precision disappears at the second copy. For integral $Z$, the integral test on $t$ copies would need squared error below $N^t-r^t$. On $H=I_N$ and $Z$ the diagonal projector onto $r$ coordinates, $G=0$, one gets **exactly** that threshold on every power. On a dense table the telescoping factor can be of order $N^{t-1}$. This describes the guarantees of literal tensoring. The [opposite construction](volume-controls.md) uses specially chosen tensor factors and nontrivial cancellations.

## 6. Exact remaining step and formal interfaces

Construct a decomposition passing (1), (2) or (4) on unbounded scales for a row of the following table. All conditions on the residual apply to the original simultaneous array, with the finite caps in that row.

| Array | Consequence of the resulting rank defect | Lean endpoint |
|---|---|---|
| $H_X$ of the reaches-one bit | Both open steps | [open_steps_of_hankel](../lean/ATG/Targets.lean) |
| $H_X(c_{3X})$ | Excludes nontrivial cycles | [noNontrivialCycle_of_cycle](../lean/ATG/Targets.lean) |
| $H_X(b_L)$ for chosen $L\ge3X$ | Excludes unbounded orbits | [noDivergentOrbit_of_stay](../lean/ATG/Targets.lean) |

The determinant tests produce the field $\mathbb F_2$. A [Lean proof with constant $1/4$](../research/volume.md) checks the same $3/7$ exponent by a different estimate of the selected determinants. See also the [integral grid argument](../lean/ATG/IntegralError.lean). The sharpened trace and binomial bounds here are paper arguments. The copied columns give $\eta=O(N/k^{1/4})$ at rank $N/16$ for high caps. Relative to (5) the gap is a factor of order $N^{4/7}/k^{2/7}$ between the two scales. Since the copy construction is integral, (1) supplies its better target of order $\sqrt N$, still a factor of order $\sqrt N/k^{1/4}$ below that upper estimate. A [separate approach for these specific columns](../rigidity/copy-threshold.md) uses additional pair laws. No unbounded family of passing decompositions has been proved.

**Literature check.** Mali’s local corpus searches for "Hankel matrix rank approximation dyadic precision determinant", "Hankel matrices spectra Collatz recurrence linear complexity" and "Collatz maximum excursion bounds density logarithmic stopping" used the public citation and abstract index. [Karras and de Weger](https://arxiv.org/abs/2601.15463) determine determinants of modular graph matrices. The odd minors used here belong to a sliding table of terminal labels. The trace references in §2 supply the comparison principle. No claim of priority follows from this partial index search.
