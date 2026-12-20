# Relative error with a free low-rank representative

**Paper implication for the actual overlapping matrices.** For any fixed rank budget, $q\ge1$, and $b=O(q)$, an error $o(\sqrt{XN})$ on any unbounded dyadic sequence now suffices. One may choose the matrix $Z$ freely and add arbitrarily large multiples of $2^q$. The finite cap $L\ge3X$ can change at each scale. The proof uses internal shortcut equations and the [fixed-target count within a prefix](prefix-cap.md). It does not need a pair distribution theorem. There is also a growing-rank version. With the adjacent synchronization estimate used to construct the [copied columns](../research/anchors.md), the same norm as those columns would suffice at rank $o(\sqrt{\log X})$ on all sufficiently large octaves with the original precision budget.

This result excludes a **fixed** exceptional component directly. A free relative approximation need not give a rank defect on its own octave. No construction at the reduced rank and required accuracy has been found.

[Local recurrence bound](local-period.md) · [Arithmetic volume](mixed-volume.md) · [Exact checks](relative_volume.py) · [Results](relative_volume.json) · [Handoff](handoffs/relative-volume.json)

## 1. Objects and quantitative test

Use $X=2^k$, $N=X/32$ and the [true bit, cycle bit or stay bit](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). The cycle bit is one on reaching 1 or leaving the cap, and the stay bit is one on staying inside forever. Take $L\ge3X$ for either finite test. Use the **same** label and cap everywhere within the comparison at scale $X$. Write

$$
 H=(f(n+j))_{X\le n<2X,\ 0\le j<N}=Z+G+E,\qquad
 G\in 2^q\mathbb Z^{X\times N},\quad q\ge1,\quad
 \epsilon=\frac{\|E\|_F^2}{XN}.
$$

Let $\operatorname{rank}_{\mathbb Q} Z\le r$ and suppose $2^\beta$ clears every square minor of $Z$. On the grid $2^b Z$ integral take $\beta=br$. Let $J=r+\lfloor\beta/q\rfloor$. Choose **one** of the following two cost rules at each scale.

| Rule | Rank parameter $R$ | Precision | Error condition |
|---|---:|---:|---:|
| Real rank on sampled blocks | $2(J+1)$ | $2^q>4R$ | $B\epsilon=o(1)$ |
| Binary rank on sampled blocks | $2^M+1$, $M$ as in [the local cost (1)](local-period.md#1-the-finite-statement) | $q\ge1$ | $B R^2\epsilon=o(1)$ |

Here $B$ is a power of two, $Y=X/B\to\infty$, and $D_Y$ counts adjacent changes of the label on $[Y,2Y)$. Set $\alpha=\log_2(3/2)$. Choose coprime integers $p,Q$ with $|Q\alpha-p|\le 1/Q$. The remaining conditions, on **one** unbounded sequence, are

$$
 \boxed{\qquad R=o(Q),\qquad Q(D_Y+1)=o(Y).\qquad}
 \tag{1}
$$

**Conclusion.** The cycle bit gives no nontrivial cycle. The stay bit gives no unbounded orbit. The true reaches-one bit gives both. One may choose different sequences for the two finite bits. Replacing $Z+G$ by an arbitrary real rank-$r$ matrix also works with $R=r+1$ and the first error condition, without an arithmetic hypothesis.

### Ready-to-use regimes

* **Fixed effective rank.** If $J$ is bounded and $\epsilon=o(1)$, choose a fixed $M$ as in the second rule and $B=256M^2$. The [local recurrence estimate](local-period.md) gives $D_Y/Y=o(1)$. Take convergent denominators $Q\to\infty$ sufficiently slowly in (1), using irrationality of $\alpha$. This works for every $q\ge1$ and arbitrary large $G$.
* **Growing rank without a synchronization rate.** Use the first rule with the same $B=256M^2$, now taking $M=O((J+1)\log(2J+2))$. It suffices that $Y\ge 2^{20}M$, $R=o(Q)$ and
$$
 Q\left(M^3(\log M)^2\epsilon+1/Y\right)=o(1).
 \tag{2}
$$
  For example, at $\epsilon=O(k^{-1/2})$ and $b\le q$, $q\ge4\log_2 N+4$, this allows $r=O(k^a)$ with any $a<1/8$ **if available on all large octaves**. Take arbitrarily large convergent denominators $Q$, then $k=\lceil Q^t\rceil$ with $1/(1/2-3a)<t<1/a$ for $0<a<1/8$. The case $a=0$ already follows from the fixed test.
* **Using adjacent synchronization.** At $L\ge X\sqrt k$, take $B=1$. Under [the manuscript estimate and cap correction in the anchor construction](../research/anchors.md#what-is-known-about-pairs), $D_X/X=O(k^{-1/2})$. Thus any $\epsilon=o(1)$ suffices under the first rule when $R=o(Q)$ and $Q=o(\sqrt k)$. For **any** $L\ge3X$, the same result holds with $\epsilon=O(k^{-1/2})$ by choosing a dyadic $Q\ll B\ll\sqrt k$ with $Q/B\to0$ and $B/\sqrt k\to0$. Indeed the same adjacent estimate on $Y$ gives $D_Y/Y=O(k^{-1/2}+1/B)$. The cap term is the probability of an early exit on either of two neighboring trajectories.
* **Selecting the scales.** In the preceding bullet it suffices to have $R=o(\sqrt k)$ on all large octaves with the indicated error. For each successive integer $\ell$ choose a convergent denominator $Q$ so large that $k=\ell^2Q^2$ satisfies $R(k)/\sqrt k\le\ell^{-2}$. Then $R/Q\le1/\ell$ and $Q/\sqrt k=1/\ell$. This does not require any bound on partial quotients.

For a prescribed unbounded sequence one can use [Rhin's inequality as stated by Rozier and Terracol, Proposition 6.3](https://arxiv.org/pdf/2502.00948#page=19), also used in [Simons and de Weger, Lemma 12](https://deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf). It gives $\|d\alpha\|_{\mathbb R/\mathbb Z}\gg d^{-13.3}$ for integers $d>0$, by using the form $d\ln3-(d+p)\ln2$ with $p$ nearest to $d\alpha$. Thus $R^{13.3}(D_Y+1)/Y=o(1)$ suffices for (1). Choose an integer $W$ with $R^{13.3}=o(W)$ and $W(D_Y+1)=o(Y)$. Dirichlet approximation and reduction to lowest terms give $Q\le W$ with $|Q\alpha-p|\le1/W$, hence $Q\gg W^{1/13.3}$. The exponent for $\ln 3$ in isolation would not justify this substitution.

## 2. Why two positive proportions persist

Suppose the corresponding conclusion fails. An unbounded orbit contains an odd unit $a$ with unbounded forward orbit. A nontrivial cycle contains an odd unit $a$ on it. For either assertion take an odd state, apply the odd shortcut once, then remove all factors of two. These operations give a unit and preserve membership in the relevant class. The fixed target $1$ gives the other class. The [capped predecessor construction](prefix-cap.md) gives a constant $\rho>0$ such that both values occur at least $\rho Y$ times in $[Y,2Y)$ for all large $Y$. Indeed a positive proportion reach each fixed target inside $[1,2Y]$ and the bounded tails, when needed, fit inside $L$ eventually. This is uniform in the choice of cap. Equations in the rest of the argument only need internal invariance and these two positive proportions.

Define $g(\theta)=f(\lfloor Y2^\theta\rfloor)$ for $\theta\in[0,1)$, extended periodically. Its mean $\mu$ lies in $[c,1-c]$ for fixed $c>0$, by the two proportions and the bounded Jacobian. Translation $T_\alpha$ on this circle satisfies

$$
 \|T_\alpha g-g\|_1\le 128(D_Y+1)/Y =: \delta.
 \tag{3}
$$

This is [the one-step rotation estimate (3)](../rigidity/copy-threshold.md#2-two-deterministic-estimates). For $x=Y2^\theta$ use $4\lfloor x/4\rfloor+1$ within distance three of $x$. Its odd shortcut is even, so either one or two steps land within a bounded distance of the normalized $3x/2$ in the octave. Away from the switch at $x=4Y/3$, each disagreement is charged to an adjacent change within a bounded distance of one of the endpoints. Telescoping gives $\|T_\alpha^j g-g\|_1\le j\delta$.

## 3. Small additive coefficients after removing a small error

The useful fact about the logarithmic coordinate is the following. Fix a real smooth function $w$ supported inside $(1,2)$, equal to 1 on $[5/4,49/32]$. Put $e(t)=\exp(2\pi i t)$.

**Lemma.** If $Q\delta=o(1)$, there is a real function $v$ on the circle with

$$
 \|v\|_\infty\le4,\qquad
 \|v-(g-\mu)\|_2=o(1),\qquad
 \sup_{\xi\in\mathbb R}
 \left|\int_1^2 w(x)v(\log_2 x)e(\xi x)\,dx\right|\ll Q^{-1/2}.
 \tag{4}
$$

**Removing the low logarithmic frequencies.** For $0<|d|\le Q/2$, the distance of $d\alpha$ to the nearest integer is at least $1/(2Q)$, by the reduced approximation $p/Q$. The same separation holds between the positive indices in this range, and between the negative ones. With $h=g-\mu$, (3) implies

$$
 |\widehat h(d)|\ll \frac{\delta}{\|d\alpha\|_{\mathbb R/\mathbb Z}},\qquad
 \sum_{|d|\le Q/2}|\widehat h(d)|^2\ll Q^2\delta^2 .
$$

The second estimate follows by packing the separated distances and summing inverse squares. Take $A=\lfloor Q/8\rfloor$, and let $F_A$ be the Fejér kernel with multiplier $(1-|d|/A)_+$. It is nonnegative with integral one, as follows by writing it as the squared absolute value of the length-$A$ geometric sum divided by $A$. The kernel $P=2F_{2A}-F_A$ has unit multiplier for $|d|\le A$, vanishes in frequency for $|d|\ge2A$, and has $L^1$ norm at most three. Thus $u=h-P*h$ has no modes through $A$, satisfies $\|u\|_\infty\le4$ and $\|u-h\|_2\ll Q\delta$.

Take $m=\lfloor Q/2\rfloor$ and put $v=m^{-1}\sum_{j=0}^{m-1}T_\alpha^j u$. It retains the same bound and missing frequencies. Since $g$ is binary, (3) and telescoping give $\|T_\alpha^j h-h\|_2^2\le j\delta$. Hence $\|v-h\|_2\ll Q\delta+\sqrt{Q\delta}=o(1)$.

**Bounding the remaining additive coefficients.** After the change of variable $x=2^\theta$, the test function in (4) is

$$
 \phi_\xi(\theta)=(\ln2)2^\theta w(2^\theta)e(\xi 2^\theta).
$$

It is smooth and zero near the ends of the unit interval. For $|\xi|\le Q/64$ and $|d|>A$, the phase derivative of $\xi 2^\theta-d\theta$ has magnitude at least $|d|/2$ and its second derivative is $O(|d|)$. One integration by parts gives $|\widehat\phi_\xi(d)|\ll |d|^{-1}$. The $L^2$ norm in these frequencies is $O(Q^{-1/2})$, giving (4) since $v$ has no other frequencies.

For $|\xi|>Q/64$ move the average of translates from $u$ to $\phi_\xi$. Two translates separated by $s$ modulo one have inner product

$$
 \ll (1+|\xi|\|s\|_{\mathbb R/\mathbb Z})^{-2}.
$$

Indeed for $0\le s<1$ split at the wrap point. The phase differences are $\xi 2^\theta(2^\sigma-1)$ with $\sigma=s$ or $s-1$. After substituting $x=2^\theta$ the amplitudes are smooth with uniformly bounded derivatives, vanishing near both ends of each piece, and $|2^\sigma-1|\gg\|s\|$. Two integrations by parts and the trivial bound give the claim. For $s=(i-j)\alpha$ the $m$ points are separated by $1/(2Q)$. Thus the sum of absolute inner products in every row of their Gram matrix is $O(1)$. The average of the $m$ translates has $L^2$ norm $O(m^{-1/2})$. Pair it with $u$ by Cauchy–Schwarz. This proves the lemma.

## 4. The simultaneous arithmetic comparison on a random block

Let $x$ be uniform on $[5/4,3/2)$ and $y$ uniform on $[0,1/32)$, independently. Work in these probability measures. Compare the kernels

$$
 K(x,y)=v(\log_2(x+y)),\qquad
 A(x,y)=f(\lfloor Yx\rfloor+\lfloor Yy\rfloor)-\mu .
$$

Equation (4) implies $\|K-A\|_2=o(1)$. The density of $x+y$ is bounded. The two possible floors for its rescaled argument differ by at most one, costing $O(D_Y/Y)$ in squared error. Also $|A|\ge c$ everywhere. The operator norm of $K$ from $L^2(dy)$ to $L^2(dx)$ is $O(Q^{-1/2})$. Indeed the period-one kernel obtained by extending $w(z)v(\log_2 z)$ from $[1,2]$ agrees on these sums. Convolution after reflection has norm bounded by the largest Fourier coefficient by Parseval, and restriction and probability normalization cost only absolute constants.

Draw $s=\lceil C R\rceil$ independent row parameters $x_i$ and $s$ independent column parameters $y_j$. Let $K_s,A_s$ be the corresponding matrices. Fix the constant $C$ sufficiently large in terms of $c$. Sampling with replacement is allowed. With probability tending to one, $\|K_s-A_s\|_F=o(s)$ by the mean squared estimate. Since $\|A_s\|_F\ge cs$ deterministically, we have $\|K_s\|_F\ge cs/2$ on this event.

Choose a further independent integer $a$ uniform on $[0,B)$. Use the **same** $a$ across the block. The sampled indices in the original $H$ are

$$
 \left(B\lfloor Yx_i\rfloor-a,\ \ B\lfloor Yy_j\rfloor+a\right).
$$

They lie in the original ranges. The sums are divisible by $B$, hence internal halving gives exactly $A_s+\mu\mathbf1$ on this block, where $\mathbf1$ is all ones. A given entry of $H$ is hit by a sampled pair with probability at most $128/(B Y^2)=4B/(XN)$ because the column determines $a$. Thus the sampled error $E_s$ satisfies

$$
 \mathbb E\|E_s\|_F^2\le4B\epsilon s^2 .
 \tag{5}
$$

A fixed phase would have paid $B^2$ instead of $B$.

**Real rank rule.** By (5), $\|E_s\|_F=o(s)$ with probability tending to one. The sum $U_s=Z_s+G_s$ then has norm at most $2R$ on any $R$ by $R$ subblock since $s=O_c(R)$ and the target is binary. Each such determinant is a multiple of $2^{q(R-r)-\beta}$ by Laplace expansion along the selected $Z$ columns. More than $r$ such columns give zero. This is the comparison step of [ATG, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L516). Here $r+\beta/q<J+1=R/2$, so the spacing exceeds $2^{qR/2}>(2\sqrt R)^R$. Hadamard bounds its size by $(2\sqrt R)^R$. All such minors vanish. The real matrix $U_s-\mu\mathbf1$ therefore has rank at most $R$ and is within $o(s)$ of $K_s$. For a direct real rank-$r$ approximation, use its sampled and centered matrix immediately.

**Binary rank rule.** This time (5) gives $\|E_s\|_F^2=o(1)$ with probability tending to one. The [local minor cost](local-period.md#2-a-local-cost-and-a-reversible-extension) gives rank below $M$ over $\mathbb F_2$ for the sampled binary target. It has at most $2^M$ distinct columns, hence after subtracting $\mu\mathbf1$ has real rank at most $R$. Again there is a rank-$R$ approximation within $o(s)$ of $K_s$.

## 5. Fourth moment and contradiction

Project onto the column space of the real approximation from §4. With probability tending to one the projection of $K_s$ retains Frobenius norm at least $cs/3$. Cauchy–Schwarz against the projection of rank at most $R$ gives

$$
 \|K_s K_s^{\mathsf T}\|_F^2\ge (cs/3)^4/R .
$$

On the other hand, expanding over two row and two column indices shows

$$
 s^{-4}\mathbb E\|K_s K_s^{\mathsf T}\|_F^2
 \ \le\ \|K\|_{\rm op}^2\|K\|_2^2+2\cdot4^4/s
 \ \ll\ Q^{-1}+s^{-1}.
$$

Indeed when both pairs of indices are distinct the expected product integrates to the squared Hilbert–Schmidt norm of $KK^*$, at most the first term. Index coincidences cost the displayed fraction by $|K|\le4$. These inequalities are incompatible by taking $C$ large in terms of $c$ and using $R/Q\to0$. This proves the criterion. A single fixed exceptional component has been excluded even though no lower density constant for that unknown component was available to choose the approximants.

The corresponding Lean endpoints are [noDivergentOrbit_of_stay and noNontrivialCycle_of_cycle](../lean/ATG/Targets.lean), with the shortcut conversions in [FiniteLabels.lean](../lean/ATG/FiniteLabels.lean). The argument above takes a different route to these conclusions. It does not prove that a particular approximate sample has deficient full-window rank. Once the corresponding conclusion is known, the cycle matrix is all ones and in the stay case one may take a cap covering all the tested finite orbits. Those matrices do have exact rank one. This relative-error argument has not been formalized in Lean.

## 6. What the construction must improve

Take $k=\log_2 X$ and $b\le q$, $q\ge4\log_2 N+4$. The quantities below use the actual overlapping table. The synchronization rate, when used, is the adjacent case of the [two cited manuscript estimates](../research/anchors.md#what-is-known-about-pairs). No assertion uses a joint distribution for moving labels.

| Regime | Rank | Frobenius error | Caps | Status |
|---|---:|---:|---|---|
| Copied width 16 | $\le N/16$ | $O(N/k^{1/4})$ | $L\ge X\sqrt k$ | Constructed under synchronization |
| Local recurrence and volume | $O(k^a)$, $a<1/8$ | $O(N/k^{1/4})$ | any $L\ge3X$ | Sufficient on all large octaves, no synchronization input |
| Adjacent synchronization and volume | $o(\sqrt k)$ | $O(N/k^{1/4})$ | any $L\ge3X$ | Sufficient on all large octaves under synchronization |
| Same with large caps | $o(\sqrt k)$ | $o(N)$ | $L\ge X\sqrt k$ | Sufficient on all large octaves under synchronization |
| Fixed effective rank | $O(1)$ | $o(N)$ | any $L\ge3X$ | Sufficient on any unbounded sequence, even for $q\ge1$, $b=O(q)$ |

Thus the error budget of the existing construction can be used, but the available rank bound exceeds the largest displayed sufficient scale by more than a factor of order $N/\sqrt k$. The first constructive test is to bound the real rank needed at relative error $o(1)$ on the actual cap graph, or to bound the rank after a dyadic correction **on a common set of sampled rows and columns**. At $L\ge X\sqrt k$ it suffices, for every fixed $C$, to approximate the sampled blocks in §4 to $o(s)$ in probability by real rank at most $R$, with $R=o(Q)$ on the selected scales. This only asks for an approximation after the random indices are chosen. It still requires one fit on the whole block. Approximation of each entry separately gives no such fit.

The [full-rank controls](volume-controls.md) explain why reference to full rank alone cannot justify a relative threshold. A single planted label change deep in the octave can have full rank and squared error only $N$ from an all-ones matrix. The moving witness lacks the two fixed positive proportions. Avoidance of 3 likewise lacks a second positive proportion. Avoidance of 5 has both positive proportions and forces a genuine obstruction to arguments that only see high edges. The odd shift $-1$ still allows the local decimations but has a cycle through 5. The odd shift $+5$ has a period-five invariant and fails the last decimation. The [exact checks](relative_volume.py) separate these cases and verify the error accounting, including unbounded-size correction examples at finite scales. Finite samples cannot prove or refute the required asymptotic construction.

### Exact replay

Run `python -B inverse/relative_volume.py --check` from the repository root. For $X=4096$, $N=128$, $B=4$, $Y=1024$, some of the output is as follows.

| Bit | $L/X$ | High rank mod 2 | High copied squared error | Zeros in lower octave | $D_Y$ |
|---|---:|---:|---:|---:|---:|
| Cycle | 3 | 1 | 0 | 0 | 0 |
| Stay | 3 | 128 | 236431 | 80 | 123 |
| Stay | 64 | 128 | 17744 | 3 | 5 |
| Cycle under $3x-1$ | 3 | 128 | 201365 | 590 | 304 |
| Cycle under $3x+5$ | 3 | 128 | 243425 | 747 | 410 |
| Multiples of five under $3x+5$ | — | 5 | 157281 | 819 | 410 |
| Avoid 3 | — | 128 | 240 | 1 | 2 |
| Avoid 5 | — | 128 | 46890 | 961 | 75 |
| One local exit colour changed | 3 | 128 | 240 | 0 | 0 |

The same tables are tested against the rank-one $Z_{ij}=(1-u_i/2^q)(1+2^q v_j)$, $G_{ij}=-2^qv_j$ with $q=80$, $u_i$ the indicator of multiples of 31 in zero-based row offsets and $v_j$ the corresponding indicator for 17 in column offsets. The corrected sum has real rank two. The checker sums (5) over every phase and address, verifies the moment expansion on a small sign matrix and checks eight reduced rotation approximants through denominator 200 by integer power comparisons. The recorded finite sign moments are diagnostics on $2f-1$, separate from the smoothed kernel in (4).

**Literature check.** Mali’s local public corpus queries included “Hankel rank matrices rigidity finite alphabet approximate periodicity Collatz” and “Rhin irrationality measure log 2 log 3 Diophantine bound 8 Collatz”. These searches did not establish the needed operator or approximation estimates. The proof supplies those estimates explicitly, using the internal rotation calculation, the indicated predecessor construction and ATG's determinant principle. The optional numerical Diophantine exponent is taken from the linked proposition. No priority claim is made.
