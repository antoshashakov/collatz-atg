# How simultaneous adelic comparison works

[Source S, December 14](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex) · [PDF](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/paper.pdf) · [Main ATG](main-proof.md) · [Collatz tests](local-tests.md) · [Index](README.md)

S uses **natural logarithms**. This guide separates three questions. Which objects share a comparison law? How can a local measurement be computed? Can that measurement be represented at several places by one controlled integral tensor? The third question is a real requirement in any proposed Collatz application. This reconstruction records the preprint's arguments and imported results. It gives no independent certification of the source.

## 1. One choice for all scales

[Definitions 1.1–1.2 and Theorem 1.3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L137-L261). A tensor functional $\Pi$ is additive on products, takes value $-\mathrm{val}(c)$ on scalars and decreases under maps at a point with integral entries. A direct sum on the entire finite set $S$ has value

$$
W(S)\ln\sum_i e^{\Pi_i/W(S)},\qquad
W(S)=\tfrac12\int_0^{2\pi}\max_{x\in S}n_\theta\cdot x\,d\theta,
$$

with maximum at width zero. Here $n_\theta$ is the unit normal at angle $\theta$. The rule is for disjoint blocks at each point of the direct sum. An ordinary sum first uses such blocks, then folds them locally. This gives a maximum plus $W(S)\ln l$ bound for $l$ summands.

Over $\overline{\mathbb Q}$ there is a homogeneous geometric $H$ with trivial valuation. For each prime $p$ a law chooses a place $v$ over it and a scale-one local functional $P_1$. On $K$ the place weights are $n_v=[K_v:\mathbb Q_p]/[K:\mathbb Q]$. Define $P_\lambda(T;x)=\lambda P_1(T;x/\lambda)$ so the valuation is $-\lambda\ln|\cdot|_v$. For every nonzero integral tensor,

$$
L_T(\lambda)=H(T)-P_\lambda(T)\ge0,\qquad
\sum_p\mathbb E L_T(\lambda)\le\lambda h_\infty(T),
\qquad
h_\infty(T)=\frac{\sum_{\sigma:K\to\mathbb C}\ln\|\sigma T\|_F}{[K:\mathbb Q]}.
$$

The **same** sample works for all tensors and scales. For two integral tensors, subtract their losses at that same sample. The sum of expected absolute deviations of the corresponding reading increments is bounded by $\lambda$ times the sum of both heights. One cannot subtract unrelated local optima and retain the law. Adding records costs no additional archimedean height when the preexisting records distinguish every assignment. [Source](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L266-L337).

A unit-distance matrix of rank $r$ with nonzero Smith factors $d_i$ has $H=\ln r$ and $P_\lambda=\ln\sum_i |d_i|_p^\lambda$. An integral scalar saturates the sum by the product formula. These are useful normalization checks.

## 2. Compactness, scales and deformations

### 2.1. Building the law

[Proof of Theorem 1.3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L695-L814). Over a totally imaginary field, use [Hodge comparison, Theorem A.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex) at scale one. Put finite losses on one side, bound infinite gains by the Frobenius heights, then mix the primes above $p$ according to local degree. Exhaust the algebraic closure by increasing such fields. Transport of an index by a wire costs at most its displacement times the log dimension, so countably many rational placements separate the functionals. Entry bounds give compact intervals, and the rules are closed. Extract simultaneous limits of geometric functionals and weak limits of the laws on products of the lower-field spaces. Compatibility of restrictions holds eventually at each pair of levels, hence throughout the limiting support. Closedness of domination for each fixed tensor with arbitrarily small slack puts **all** inequalities on that support. No uncountable intersection of probability-one sets is needed. Pass finite sets of primes to the limit and use nonnegative losses. Dilation now supplies the entire positive half-line of scales.

### 2.2. First-order loss

[Lemma 2.1 and Corollary 2.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L816-L1044). Separate movement of individual indices would include mixed endpoint configurations even when every leg is translated together. Split a tensor power using exterior multiplication and contraction on a large auxiliary wire. On degree $l$, $D_vL_u+L_uD_v=\delta_{uv}I$. Choose $l$ so the logarithms of the two adjacent dimension ratios, divided by the number of copies and multiplied by the distance, tend to opposite row-mean differences. Compute each summand either at the interpolated position or by moving one operator to an endpoint. The mixed coefficient in the midpoint bound first becomes $1/4$, then halves at each repetition. Uniform continuity in placements gives joint convexity and translation invariance.

The perspective $\lambda P_1(x/\lambda)$ is convex, so $L_T$ is nonnegative and concave. It cannot have a negative secant slope on an unbounded positive half-line. Also $L_T(\lambda)/\lambda$ decreases with $\lambda$. Monotone convergence gives

$$
\sum_p\mathbb E\lim_{\lambda\downarrow0} L_T(\lambda)/\lambda\le h_\infty(T).
$$

For matrices the derivative at $p$ is $\ln p$ times the **average** valuation of the nonzero Smith factors. Counting rank drops discards deeper divisibility.

### 2.3. Gauss extension

[Definitions 2.3–2.6 and Proposition 2.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1056-L1236). Give formal variables weights $t$ in their Gauss valuation. For polynomial tensors $T$ of degree at most $D$ in $d$ variables, the extended value differs from

$$
\frac1n\max_e\{\Pi([U^e]T^{\otimes n})-t\cdot e\}
$$

by at most $W(S)n^{-1}\ln\binom{nD+d}{d}$. At value-group weights rescale variables, evaluate on tuples with Zariski-generic reductions, and take an ultrafilter limit. The forward inequality is the ordinary sum bound. For the reverse, choose generic evaluation tuples where the resulting value is nearly attained and the interpolation determinant is a unit. The inverse is integral, so coefficient extraction costs only the log number of terms. Approximate arbitrary weights by the dense value group. First-order loss and wire continuity approximate $H$ itself by the local systems. Joint convexity in weights and placements and measurability follow from the formula. A bound discarding the binomial term must keep $d,D$ fixed in the limit or recheck its growth.

### 2.4. Height inequality with Newton cuts

[Definitions 2.7–2.10, Theorem 2.11 and Lemma 2.12](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1237-L1470). For $T(X)\ne0$ over $\mathcal O_K[X]$ with weight $t$, write $C=H_t(T)$. Choose a finite set $\mathcal B$ containing all infinite places. Independently at each such place, choose $T(X)=S(X,d)$, keeping prefixes of auxiliary variables formal in successive states $S_i$. Give each a mass $m_i\ge0$ and a weight shift $w_i$ that vanishes on the evaluated coordinates. Write $C_i=H_{t+w_i}(S_i)$. At log radii $\rho\ge(0,\ln|d|_v)+\lambda^{-1}\sum m_i w_i$ impose a log norm bound $M$ on the product of circles at infinity or on the corresponding Gauss coefficients at finite places. Then

$$
\sum_{v\notin\mathcal B} n_v\,\mathbb E_v[C-P_t(T)]\le
\sum_{v\in\mathcal B}n_v\left(\lambda M_v+\sum_i m_{v,i}(C_{v,i}-C)\right).
$$

[Reconstruction of the proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1471-L1687). Choose a single coefficient of $T^{\otimes n}$ nearly attaining $C$. A normalized exponent $e/n$ meeting $C_i+w_i\cdot e/n\le C-\delta$ identifies a whole group of coefficients of low geometric value. Because the states keep prefixes, groups nest or are disjoint. Remove the maximal groups only once. At every surviving exponent add the reversed inequalities with the prescribed masses. The radius budget and Cauchy or Gauss bound now control the remaining norm. This accounting fails for arbitrary overlapping families that split a removed group.

Different places may remove different sums. Combine their corrections using scalars exponentially near the relevant indicator at each designated place and near zero at the other test places. Congruences come from CRT. Approximation at infinity comes from shrinking a translated integer lattice by a denominator spread over a fixed set of extra primes. Each extra prime individually costs at most $\delta/2$ per copy, absorbed by the strict drop. This produces **one** global tensor retaining the geometric value per copy. Apply the comparison with denominators, using the product formula for common scalar factors. Send $n\to\infty$, then $\delta\downarrow0$, then exhaust the desired places. Mere divisibility of different tensors at different primes would never permit this last step.

## 3. Taps, directional costs and entropy

[Definitions 3.1–3.3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1731-L1826). A tap appends a basis vector for a function of the summation variable. The presentation matters, since a new tap can separate cancelling terms. Dropping a tap is an integral local operation. Copies inside the convex hull of existing readers are free by joint convexity. Infinite legs require valuation growth at least linear in the sum of their indices up to a constant. Increasing finite truncations have bounded values by a geometric series. A simultaneous restriction uses maps independent of the selected assignment at each truncation.

[Lemma 3.4 and Proposition 3.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1846-L1901). Add an independent variable $y$ in the group of a readable $x$. A tap of $x+y$ costs at least one of $x$ alone. Give the second variable two nearby taps and translate them. When their segment crosses the desired output, it supplies $y$ for free and the mixed and unmixed values agree on an interval. Convexity and translation invariance bound the mixed value from below everywhere. Collapse the two taps. Choosing $y$ as an independent shared label and replacing it by $y-x$ bounds the cost of adding readers $B$ to readers $A$ by $(W(A\cup B)-W(A))\ln q$ even locally.

[Definitions 3.6–3.13 and Proposition 3.15](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1916-L2207). Restrict directions to a closed arc $I$ inside $n\cdot e>0$ and use $W_I(A)=\tfrac12\int_I \max_{a\in A}n\cdot a\,d\theta$. The rear cone consists of $v$ with $n\cdot v\le0$ on $I$. Place extra copies of each input on the boundary of a large square in that cone. Subtract the cost of those copies plus the input at the origin. As the square expands, directions outside $I$ cancel. The remaining limit for a shared label at $A$ is $W_I(A)\ln q$. In particular copying a tap from $ae$ to $be$ now costs $(b-a)_+W_I(e)\ln q$ on a fresh uniform label.

A context includes **every assignment** of its finite input alphabets, a nonzero term for each and collectively separating taps. To compare any two such bodies, select a nonzero coordinate for each assignment of the first and use its reciprocal to prepare the second with a fixed auxiliary tensor. Separation makes the selection dual, so this works with arbitrary common extra factors. Conversions both ways uniformly bound the subtracted cost. Convexity in square size then yields its finite limit. Translation of the body alone adds $\sum_i W_{I_i}(v)\ln|X_i|$.

[Proposition 3.17](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L2221-L2385). For a value $f$ using inputs of sectors contained in $I$, copying it from $A$ to $B$ costs at most

$$
\big(W_I(A\cup B)-W_I(A)\big)\operatorname{Ent}(f)
$$

under independent uniform assignments. Choose a near-maximizing empirical type **after** adding the tap. This is a legal projection because every input is readable at one common distant point. A fixed type entropy deficit would cost an amount growing linearly in the distance to that point while body conversions cost a bounded amount per copy. Thus the maximizing type approaches uniform. The new tap then uses at most the exponential of the pushforward entropy per copy. For a rare correction, one pays the binary flag entropy plus its probability times the log alphabet size. [A sharp special case for Collatz](local-tests.md) uses conditional coding in both directions.

[The remaining rules, Lemma 3.20 and Proposition 3.21](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L2387-L2515). Extensions retain the old variables and factors, so the original marginal law is unchanged. Reindexing is allowed blockwise by invertible changes depending on strictly smaller sectors. At the appropriate rear points those dependencies are free. For adelic comparison, all bodies and deformations must use matching variables, sectors, formats and separating taps, with termwise specialization. The rear taps then preserve the required norms. The same subtraction cancels on each side, and Fatou's lemma retains the height inequality.
