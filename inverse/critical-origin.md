# Which positive origins can still give a heavy trit row?

**Paper upper for boundedness.** One can impose a strict growth test on every prefix from the remaining origin to the first crossing of the target. The pure slope must beat a product larger than one. The price for removing all larger origins is still a power of the cutoff. The test can rule out returns to a whole interval above the origin, even though such returns would meet a strict growth test with threshold one.

The main upper and its elementary variant do not use any new irrationality theorem. §§4–5 use the separate OpenAI curve-period approximation and subspace theorems for the return bounds. These are external inputs. They are not deductions from the spectral estimates of arithmetic tensor geometry.

[Exact finite replay](critical_origin.py) · [Data](critical_origin.json) · [Upper report](handoffs/critical-origin.json) · [Arithmetic report](handoffs/critical-gaps.json)

## 1. The finite test

On positive odds put $x_i=S^i a$, $Sx=(3x+1)/2^{e(x)}$, $e(x)=v_2(3x+1)$. Write
$$
 E_t=\sum_{i<t}e(x_i),\qquad R_t=\frac{3^t}{2^{E_t}},\qquad
 W_t=\prod_{i<t}\frac{3x_i}{3x_i+1},\qquad x_t=aR_t/W_t.
$$
A **simple** path has distinct odd vertices. Use any fixed function $D$ on positive odds satisfying
$$
 D(x)\ge1,\qquad
 C_D:=\sup_{\text{finite simple paths}}
       \prod_{i<t}D(x_i)<\infty.                                      \tag{1}
$$
A useful choice for computation is
$$
 D(x)=1+K\,2^{-\lfloor d\log_2 x\rfloor},\qquad K>0.
 \tag{2}
$$
The parameters $d,K$ are fixed. One may take $d=19/20$ by elementary counting, or any $d>0.93084$ using the mixed Fourier estimate below.

Take an integer target $Y\ge2$. Test only positive odd $a<Y$ with $3\nmid a$. Require that the first odd crossing time $l=\min\{i:x_i\ge Y\}$ is finite, and
$$
 \boxed{\qquad
 R_t>\prod_{i<t}D(x_i)\qquad(1\le t\le l).
 \qquad}                                                           \tag{3}
$$
Let $A_D(Y)$ be the smallest passing $a$, with value $Y$ when there is none. This is a finite integer test for rational $d,K$ in (2). Discard a path as soon as a prefix fails or a vertex repeats. Indeed a repeating path below $Y$ never crosses, and there are fewer than $Y$ odd vertices below the target. The function $A_D(Y)$ is nondecreasing in $Y$ by truncation at a smaller crossing.

Use the heavy sum $B(Y,n)$ and the entropy loss $\Delta(Y,n)$ from [the single trit row](shell-return.md), with threshold $\sqrt Y$ and interval $[Y,3Y/2)$. For the first estimate take any $n\ge1$. For the second take $n\ge Y^{0.96}$. Then
$$
 \boxed{\begin{aligned}
 B(Y,n)&\ll_D A_D(Y)^{-0.0691},\\
 \Delta(Y,n)&\ll_D 1+(\ln Y)A_D(Y)^{-0.0691}.
 \end{aligned}}                                                   \tag{4}
$$
Thus for $k\ge n\ge Y^{0.96}$ and $L\ge3\cdot2^k$, the actual fraction of late exits obeys, for each $N>0$,
$$
 \Lambda_{k,L}\ll_{D,N} A_D(Y)^{-0.0691}+(\ln Y)^{-N}.
$$
The power $0.0691$ uses [*Mixed Fourier moments*, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1) as in [the extended record upper](record-upper.md#41-extending-the-short-part-through-five-thirds-of-the-available-bits). Without that input one may replace this power by $0.05$, using §1 of that upper and a fixed $\kappa$ sufficiently close to $\log_2 3$ from above. For this version (2) with $d=19/20$ suffices. The trit estimates continue to use Tao's stabilization bound as detailed there.

**Missing upper.** It would suffice that for each $M$ there is one target $Y>M$ for which no tested unit through $M$ passes (3). This gives $A_D(Y)\to\infty$, so (4) and [the checked late-exit implication](../lean/ATG/LateStay.lean) give the official boundedness step. The same finite criterion follows directly from the path argument in §3, independently of trit estimates and density theorems. We have no proof that these surviving unit origins disappear.

## 2. Why the extra product is affordable

Let $P(R)$ bound the number of odd values at most $R$ on any finite simple path. We use [the path packing arguments in §3 here](../atg/late-trace.md#3-which-representatives-can-matter),
$$
 P(R)\ll_\nu R^\nu \quad\text{for every }\nu>p,\qquad
 p=
 \begin{cases}
 H_2(1/\log_2 3)=0.94995552\ldots &\text{elementary},\\
 0.93084 &\text{with mixed Fourier}.
 \end{cases}                                                      \tag{5}
$$
Here $H_2$ is binary entropy in bits. For clarity, a simple odd path stays simple when the intervening shortcut steps are restored. Repeating an even value would repeat the odd value reached by successive halvings.

For the elementary bound take $R=2^j$, restore the shortcut and discard the last $j$ dates. Choose $1/2<r<1/\log_2 3$. Of the starts in $[1,R]$, at most $R^{H_2(r)}$ have more than $rj$ odd departures in the next $j$ steps by the binary parity bijection and the binomial tail. The other dates give distinct images after $j$ steps, bounded by $3^{rj}+(3/2)^j$ from the affine formula. Thus the same counting function for all shortcut vertices satisfies a recursion with these two errors and the count at a power $R^\xi$, $\xi<1$. Choose $r$ close enough to $1/\log_2 3$ for the desired exponent and induct, rounding to powers of two.

With mixed Fourier, remove the last $\lfloor5j/3\rfloor$ dates. Apart from $O(R^{0.93084+0.989\eta})$ exceptional starts, some image in that window falls below $R^{1-\eta}$ by the actual-height clause of the theorem with $w=\eta j$. There are at most $1+\lfloor5j/3\rfloor$ preimage dates on this path per such image. For fixed sufficiently small $\eta>0$ the recursion with this extra factor still gives (5).

In either case take $p<\nu<d$. Summing $P(2^{h+1})2^{-hd}$ gives a uniform bound on $\sum_i x_i^{-d}$ along every simple path. Since
$$
 x^{-d}\le2^{-\lfloor d\log_2 x\rfloor}<2x^{-d},
$$
(2) obeys (1). The same argument with $d=1$ gives $W_t\ge c_0>0$ absolutely on every simple path. No restriction on the total height attained on the path is needed.

## 3. Moving the start without losing the power

Suppose an arbitrary positive odd $b<Y$ reaches $[Y,\infty)$ for the first time at odd step $l$. Write $z_i=S^i b$. This first-crossing path is simple. On $1\le i\le l$ take the **last** minimizer $s$ of
$$
 U_i=\frac{R_i(b)}{\prod_{h<i}D(z_h)}.
$$
The choice to omit zero makes $a=z_s$ prime to three. If $s<l$, the ratios $U_{s+t}/U_s>1$ give precisely (3) for $a$. If $s=l$, use $a\ge Y$ instead. In both cases,
$$
 A_D(Y)\le a
   =b\,\frac{U_s\prod_{h<s}D(z_h)}{W_s(b)}
   \le \frac{3C_D}{2c_0}\,b ,                                      \tag{6}
$$
since $U_s\le U_1\le3/2$. The constant is independent of the target and the start.

Now use [(10) of the record upper](record-upper.md#41-extending-the-short-part-through-five-thirds-of-the-available-bits) with cutoff $H=Y/2$. Each nonzero retained term from an origin $b$ requires a visit at or above $Y$. Hence $b\ge 2c_0 A_D(Y)/(3C_D)$. The total return price on one trajectory is at most two, so, with $\lambda=5/3$,
$$
 F_\lambda(Y/2)
 \le 2\sum_{\substack{b\ge 2c_0A_D(Y)/(3C_D)\\
                     b\text{ passes the }\lambda\text{ prefix count}}}\frac1b
 \ll_D A_D(Y)^{-0.0691}.
$$
This is precisely the reciprocal tail in §4.1 of that reference. The discarded tail $(Y/2)^{-0.0691}$ is smaller up to a constant. This proves (4), and the late bound follows from [the finite shell estimate](shell-return.md#1-a-finite-crossing-from-almost-every-unit-of-exit-mass). The weaker exponent follows by the original tail in [§4](record-upper.md#4-summing-all-large-origins-without-paying-for-the-targets) instead. The argument never assumes a uniform bound on the inverse cone at the critical slope $\log_2 3$.

**Standalone implication.** An unbounded positive orbit has an unbounded odd orbit after removing any initial halvings and using odd acceleration. Indeed each even excursion is bounded by the preceding ordinary odd output. For a fixed such $b$, (6) would bound $A_D(Y)$ for every $Y>b$. Conversely, if every positive orbit is bounded, for each $M$ there is a common finite upper bound for all orbits starting through $M$, giving $A_D(Y)>M$ above it. This proves the equivalence independently of (4). Only the bound (4) estimates a trit row of arbitrary depth.

One may equivalently ask for the following **upper** inequality at just one time for each sufficiently large unit $a$,
$$
 \exists\,t\ge1\quad
 3^t \ \le\ 2^{E_t(a)}\prod_{i<t}D(S^i a).                          \tag{7}
$$
To prove sufficiency, take any escaping odd path. Its simple vertices tend to infinity. Starting arbitrarily late, $U_i$ along the remaining infinite tail tends to infinity since $R_i=x_iW_i/x_0$ and both product bounds are uniform. Its last minimum after the first step gives an arbitrarily large unit satisfying the strict opposite of (7) for all $t$. Conversely, a bounded positive odd orbit enters a cycle. On it the product of the pure multipliers is strictly below one, by the identity with $W$ and positivity of the states. Hence (7) eventually holds. This gap in the proof remains even for $K$ as large a fixed constant as desired. Sending $K$ to infinity in (6) is invalid since $C_D$ depends on it.

### 3.1. A direct power upper for the actual cells at a high cap

The [two-clock estimate, (1)–(3)](../research/record-cap.md#1-statement-and-construction) permits a direct application of (6), with the logarithmic remainder removed. Put $X=2^k$, $N=X/32$, and let $x=n+j$ range over the overlapping cells there. Take $L\ge3X$ and set
$$
 Y=\lfloor(2L-1)/3\rfloor+1,\qquad A=A_D(Y).
$$
For $L\ge X^2$ one gets
$$
 \boxed{\qquad
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}
 + \sqrt k\sum_{y>L}\max_j
       \Pr\{\tau_L(x)=j,\ F_L(x)=y\}
 \ll_D A^{-0.0691}.
 \qquad}                                                          \tag{6a}
$$
Here the maximum runs over exit dates independently for each $y$. At $L\ge3X$ the late-exit fraction satisfies
$$
 \Lambda_{k,L}\ll_D A^{-0.0691}+X^{-0.025}.
 \tag{6b}
$$

Indeed the last odd departure giving $Tz>L$ requires $z\ge Y$. From every odd start $b<Y$ on that exit path the orbit crosses $Y$ in odd steps. Consequently **every** odd vertex through that departure is at least $c_D A$ by (6), for some $0<c_D\le1$. The intervening even values, including possible initial halvings, are no smaller than the next odd one. The exit value itself exceeds $L$. Thus the peak estimate with guard $B=\max(1,\lfloor c_D A\rfloor)$ proves the second term of (6a). Any exit implies $A\ll_D X$.

In the record-cap estimate choose $H=X$ for a high cap, and $H=\lfloor\sqrt X\rfloor$ for a linear or larger cap. Each listed start $b$ must then be at least $c_D A$. On this range the retained list passes the full $5/3$ screen by [that paper, §3](../research/record-cap.md#3-discarding-the-larger-origins). Summing its reciprocal bound from $c_D A$ upwards costs $O_D(A^{-0.0691})$. The remainder $X^{-0.0691}$ at high caps is absorbed since $A\ll_D X$ when there is an exit. At a linear cap $H^{-0.0691}\ll X^{-0.025}$. This proves the remaining assertions. In particular (6a) applies to the explicit all-ones rank-one approximation, with no denominator or divisible error.

## 4. How far above its start must a retained path remain?

Use (2) with fixed $K>0$. At any $1\le t\le l$ of a retained path, define the negative power mean
$$
 M_t=\left(\frac1t\sum_{i<t}x_i^{-d}\right)^{-1/d}.
$$
It lies between $a$ and $\max_{i<t}x_i$ since all positive-prefix states exceed $a$. Write $r_t=R_t-1$. The product already gives, without any irrationality theorem,
$$
 \frac{x_t-a}{a}>r_t>Kt\,M_t^{-d}.                                 \tag{8}
$$
Also $r_t\ge2^{-E_t}>3^{-t}$ by $3^t>2^{E_t}$ and integrality. In particular $r_t\gg_{d,K} M_t^{-d}\ln(2M_t)$. Split at $t=d\ln M_t/(2\ln 3)$ to see this. For example on trajectories with $M_t\le C a$ for fixed $C$, the elementary choice $d=19/20$ excludes returns within $c\,a^{1/20}\ln a$ of the start, for a suitable $c>0$.

### 4.1. The exact period-field input

[Principia n-0761b91ac5](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0761b91ac5) already used the prime-log ratio in Collatz and gave a related conditional smooth-part estimate for two reduced clocks on cycles. Its caution about the proof placeholders in the **challenge statements** is correct. At the same revision, the [separate solution file](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean) supplies proofs. [Andrew Sutherland's independent verification report](https://math.mit.edu/~drew/leopoldt/) records the comparator and axiom checks at that revision. See the [approximation log](https://math.mit.edu/~drew/leopoldt/logs/CurvePeriodApproximation.judge.log) and [subspace log](https://math.mit.edu/~drew/leopoldt/logs/CurvePeriodSubspace.judge.log). These checks concern the external statements. Their application to the positive integer paths here is a paper deduction.

A larger power uses OpenAI's [family 382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md), specifically [the field definition](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L12-L29) and [the theorem on the irrationality exponent](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L54-L59). This uses a **field** inside $\mathbb C$, with base $\overline{\mathbb Q}$, generated by iterated integrals on smooth affine curves with piecewise $C^1$ paths and algebraic endpoint evaluations. The theorem requires a real irrational number whose complex image is in that field. It does not require the quotient itself to be one integral.

Here the algebra is $\overline{\mathbb Q}[z,z^{-1}]$, smooth by localization of the affine line, with cotangent module freely generated by $dz$, of rank one at every stalk. For $r=2,3$ let the path of algebra homomorphisms evaluate at $z=1+(r-1)s$ for $0\le s\le1$. Define the evaluation for all real $s$ using this formula wherever it is nonzero and evaluating at $1$ at its sole zero. This agrees with the original formula on a neighborhood of the entire interval. Evaluation of each Laurent polynomial is continuously differentiable on the whole interval and both endpoint values are algebraic. The length-one word, with the single pair $(z^{-1},z)$, gives the integral of $(r-1)/(1+(r-1)s)$ and hence the real $\ln r$. Since $\ln2\ne0$, the field contains
$$
 \gamma=\frac{\ln3}{\ln2}.
$$
Unique factorization excludes $3^v=2^u$ for positive $u,v$, so $\gamma$ is irrational. The same prime-ratio application with reciprocal orientation appears in [TianChi Huang, §4, proof of Corollary 1.2 and §5](https://arxiv.org/pdf/2612.29229#page=5). The Lean theorem on the irrationality exponent is an external input here. We did not rerun its formalization.

The exponent-two statement implies for each $\epsilon>0$ a $c_\epsilon>0$ with
$$
 |t\gamma-s|\ge c_\epsilon t^{-1-\epsilon}
 \qquad(t\ge1,\ s\in\mathbb Z).
$$
Indeed approximants of exponent $2+\epsilon$ have bounded denominators, and each of the remaining finitely many denominators has positive minimum error. By $R_t=2^{t\gamma-E_t}>1$ this gives $r_t\gg_\epsilon t^{-1-\epsilon}$. Combine with (8), raising the latter bound there on $r_t$ to $1+\epsilon$ and multiplying, to obtain
$$
 \boxed{\qquad
 \frac{x_t-a}{a}>r_t\gg_{d,K,\epsilon}
 M_t^{-d(1+\epsilon)/(2+\epsilon)}.
 \qquad}                                                           \tag{9}
$$
For every $\zeta>0$ choose $d>0.93084$ sufficiently close to $0.93084$, then $\epsilon$ sufficiently small. For all sufficiently large passing $a$, a return to
$$
 [a,\ a+a^{0.53458-\zeta}]
$$
requires that the path has first exceeded $a^{1+\sigma}$ for some $\sigma=\sigma(\zeta)>0$. Indeed $M_t\le a^{1+\sigma}$ otherwise and $(1+\sigma)d(1+\epsilon)/(2+\epsilon)<0.46542+\zeta$. The result holds at *every* prefix up to first crossing. With the elementary count in (5) and the same period-field input one may use $0.525-\zeta$ instead.

The constants in the Diophantine estimates are ineffective here. For comparison, the $n=2$ case of [G. V. Chudnovsky, Corollary 1.2](https://arxiv.org/pdf/2611.30820#page=2) gives a valid alternative with $t^{-2-\epsilon}$. Its power in (9) becomes $d(2+\epsilon)/(3+\epsilon)$. That result alone would not give (9) as displayed.

## 5. A penalty on the smooth parts of all three clocks

There is a stronger arithmetic restriction at the same retained origins, using [OpenAI's projective subspace theorem, lines 135–154](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L135-L154). It is important to fix a finite set $\mathcal P$ of primes in advance. Write $[m]_{\mathcal P}=\prod_{p\in\mathcal P}p^{v_p(m)}$ for $m>0$.

For a prefix of $t$ odd steps put $s=E_t$, $g=\gcd(t,s)$, $u=t/g$, $v=s/g$. The three clocks are $t$, $s$ and $s-t$, counting odd, total and even shortcut departures respectively. Since $R_t>1$, $t\le s<\gamma t$. Put
$$
 J=\begin{cases}
 [uv(v-u)]_{\mathcal P}& v>u,\\
 1& v=u.
 \end{cases}
$$
Then for every $\epsilon>0$,
$$
 \boxed{\qquad
 r_t\gg_{\epsilon,\mathcal P}
          g^{2+\epsilon}J\,t^{-1-\epsilon}.
 \qquad}                                                           \tag{10}
$$

To verify the external hypotheses take the number field $\mathbb Q$, dimension two, the standard embeddings at infinity and at the primes in $\mathcal P$, and the primitive vector $(u,v)$. Its projective log height is $\ln H$, $H=\max(u,v)$, and each finite-place sup norm is one by coprimality. The infinite rows are $(1,0)$ and $(\gamma,-1)$, independent over $\mathbb C$ with entries in the field verified in §4. At each selected prime take two distinct rows from the forms $u,v,v-u$. Each pair has determinant $\pm1$, with rational entries, so these finite-place coefficients are algebraic as required. For $v>u$ at most one of the three values is divisible by a given prime. Include that form when it exists. There are only finitely many choices of all the local matrices because $\mathcal P$ is fixed.

The normalized product in the theorem is exactly
$$
 \frac{u\,|\gamma u-v|}{H^2 J}.
$$
Outside finitely many rational lines this is at least $H^{-2-\epsilon}$. Each line contributes at most one positive primitive vector, and $\gamma$ is irrational. Reducing the constant absorbs all exceptions. Since $H\le\gamma u$, we obtain $|\gamma u-v|\gg J u^{-1-\epsilon}$. The remaining case $u=v=1$ follows directly. Multiply by $g\ln 2$ and use $r_t\ge\ln R_t$ to prove (10).

For example $g^2J\ge[t]_{\mathcal P}$, and likewise for $s$ or positive $s-t$. If $t$ is supported on $\mathcal P$, then $r_t\gg_\epsilon t^{-\epsilon}$ with implicit dependence on $\mathcal P$. By (8) this gives
$$
 r_t\gg M_t^{-d\epsilon/(1+\epsilon)}.
$$
Thus if $M_t\le a^C$ for fixed $C$, a return at a power of two in the odd clock must satisfy $x_t-a>a^{1-\zeta}$ for any fixed $\zeta>0$ once $a$ is sufficiently large. The same conclusion holds when the total clock $s$ is supported on $\mathcal P$. In particular a return with a polynomial upper bound on its intervening heights and a fixed power saving on its displacement cannot have either of these two smooth clocks. There is no uniformity in an expanding prime set.

## 6. Extra weight for paths staying in a short multiplicative interval

The flexibility in (1) also permits a stronger test near the origin. If all $x_i$ for $0\le i<t$ lie in $[a,2a)$, (3) implies $1<R_i<2$ for $0<i<t$. Hence $E_i=\lfloor i\gamma\rfloor$. The successive gaps are the differences of consecutive floors, a mechanical word. Among factors of length $m$ there are at most $m+1$ possibilities, since translating the initial phase in $[0,1)$ changes the partial sums only at the $m$ cuts $1-\{j\gamma\}$, $1\le j\le m$.

Take $m=\lceil\log_3(4a)\rceil$. Any such factor has division total at least $\lfloor m\gamma\rfloor$, so the corresponding starting values with the same factor agree modulo a power of two greater than $a$ by binary parity lifting. Two of these values in $[a,2a)$ would coincide, impossible on the simple path. Thus $t-m\le m+1$ if $t>m$. This gives $t=O(\ln(2a))$ and the period-field bound gives $x_t-a\gg_\epsilon a/(\ln(2a))^{1+\epsilon}$. Compare [rStation 222, Theorem 1](https://rstation.ai/problems/collatz/papers/222/v1) on general trajectories within one octave. The one-sided inequalities (3) allowed the shorter mechanical-word argument here.

### 6.1. Four or eight times the starting value

For $w=2$ or $3$ define a test $I_w(x)$ by looking at the first $1+\lfloor\log_3 x\rfloor$ odd vertices starting at $x$, including $x$ itself. It is one if their maximum is at most $2^w$ times their minimum, zero otherwise. Put
$$
 p_w=\frac{\log_2 w+(2-\gamma)\log_2((w+1)/(2w))}{\gamma}.
$$
In particular $p_2=0.5222482\ldots$ and $p_3=0.8468220\ldots$. For any fixed $d_w>p_w$ we may multiply (2) by
$$
 1+K\,I_w(x)\,2^{-\lfloor d_w\log_2 x\rfloor}.                      \tag{11}
$$
Either or both factors preserve (1). This is an elementary counting result. It uses no assumption on two-sided orbit statistics.

Indeed fix $A\le x<2A$ and put $m=\lfloor\log_3 A\rfloor$. A passing $x$ has $x_i\ge A/2^w$ for $0\le i\le m$. By $E_i=i\gamma-\log_2(x_i/x)-\log_2 W_i$, all $E_i-i\gamma$ are in a single interval of length $w+O(m/A)$ containing zero. Cover the possible intervals by a fixed finite set of intervals of length $w+\eta$ for arbitrarily small fixed $\eta>0$ and sufficiently large $A$. In one such interval with lower endpoint $b$, position $i$ permits integers starting at $L_i=\lceil i\gamma+b\rceil$. There are $w$ choices, with a possible extra choice on at most $(\eta+o(1))m+O(1)$ indices by equidistribution of irrational rotations.

The differences $L_{i+1}-L_i$ are one or two. The ones occur $(2-\gamma)m+O(1)$ times by telescoping, and never consecutively since $2\gamma>3$. Each gives a disjoint pair of positions. Except for pairs involving an extra choice, or index zero, at most $w(w+1)/2$ of the $w^2$ possibilities on this pair respect $E_{i+1}\ge E_i+1$. In fact the two indices within the allowed lists must be nondecreasing. All exceptions together cost at most a factor $2^{O_w(\eta m)+o(m)}$. The count of gap lists is therefore at most
$$
 2^{m[\log_2 w+(2-\gamma)\log_2((w+1)/(2w))+O_w(\eta)+o(1)]}.
$$
Each fixes the first $E_m$ shortcut parities, where $2^{E_m}\gg_w A$. There are $O_w(1)$ lifts to the octave. Sending $\eta$ to zero gives at most $A^{p_w+o(1)}$ passing integers. Hence $\sum_{x\text{ odd}} I_w(x)x^{-d_w}<\infty$, proving the claim.

Now take a retained prefix with $x_i\le 2^w a$ for all $0\le i<t$. Since $x_i\ge a$, if $t>2(1+\lfloor\log_3(2^w a)\rfloor)$ at least half the initial positions pass $I_w$. From (11) we get $r_t\gg t a^{-d_w}$. Combine with (9)'s Diophantine input. For smaller $t$ use the logarithmic-time bound directly. With $d_w$ sufficiently close to $p_w$ from above, this excludes returns to
$$
 [a,a+a^{1-p_w/2-\zeta}]
$$
for all large passing $a$ and any fixed $\zeta>0$. For a single concrete choice $d_2=0.523$ and $d_3=0.847$, the displacement exceeds $a^{0.738}$ before exceeding $4a$ and $a^{0.576}$ before exceeding $8a$. Both requirements can be enforced simultaneously with (9)–(10). The extra tests (11) are based on the orbit from their own arguments, so computing them at the end of a first-crossing path can require a look ahead of $O(\ln(2Y))$ odd steps.

### 6.2. Stronger weights from existing counts

The elementary $p_2$ above equals $d_0$ of [Weaver, rStation 145, (2)](https://rstation.ai/problems/collatz/papers/145). The same paper's Theorems 1, 4 and 6 yield substantially better weights. We also use the shortcut band estimate of [Principia n-860eb42bee](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-860eb42bee). We take these counts as external inputs with ineffective onsets. The change here is to apply a sparse extra factor throughout (3), instead of using only the upper on residence time.

Put $h=\lfloor\log_2 x\rfloor$. For each row of the table below multiply $D(x)$ by $1+K2^{-\lfloor d' h\rfloor}$ if its test passes. The oscillation is maximum minus minimum over $0\le i\le h+5$ on the odd clock, including $E_0(x)=0$. The shortcut test includes both endpoints over $0\le j\le\lceil4h/3\rceil$.

| Test at $x$ | $d'$ | Bound required on $x_i$, $0\le i<t$ | Result on passing origins for large $a$ |
|---|---:|---:|---:|
| $\operatorname{osc}(E_i(x)-\gamma i)<2$ | $0.4334$ | $4a$ | $x_t-a>a^{0.78329}$ |
| $\max T^j x\le7.69\min T^j x$ | $0.499996$ | $5.12a$ | $x_t-a>a^{0.750001}$ |
| $\operatorname{osc}(E_i(x)-\gamma i)<3$ | $0.6551$ | $8a$ | $x_t-a>a^{0.67244}$ |

For an oscillation test with width $w$, take $\phi=\max_i(E_i-\gamma i)$ on the test window. It belongs to $[0,w)$, and
$$
 0\le\lfloor\phi+i\gamma\rfloor-E_i\le w-1.
$$
For $x\in[2^h,2^{h+1})$, the window $h+5$ covers the depths in Theorems 1 and 4 at $\lambda=\gamma$ and source length $2^{h+1}$, since their unrounded depths are at most $(4/3)(h+5)/\gamma$. The resulting counts per octave have exponents $0.433399$ and $0.655$ respectively. For the shortcut test the range of $J_j-j/\gamma$, with $J_j$ counting odd departures, is at most $\log_3(7.69)+O(h2^{-h})$ from the multiplicative formula. This is strictly below $743/400$ for large $h$, so n-860eb42bee applies at length $2^h$ with no omitted observations and gives the exponent $0.499995$. Each count exponent is less than its $d'$. Summing the weights proves (1).

Suppose next the indicated bound on $x_i$ holds. At width $w$, omit from consideration any local window that touches the top strip $[2^w(a-b),2^w a]$, taking $b=10\lceil\log_2(2a)\rceil$ longer than every local window. As in Theorem 6 of the cited paper, at most $O(b^2)$ windows are lost by distinctness. Elsewhere, for windows inside this prefix,
$$
 \operatorname{osc}(E_i-\gamma i)
 \le \log_2(2^w(1-b/a))+\frac{b}{3a\ln 2}<w,
$$
using the multiplicative formula relative to each local starting point. For the middle row, every shortcut state between the given odd vertices lies in $[a,7.69a]$ since $(3\cdot5.12a+1)/2\le7.69a$ for large $a$. Windows within this portion all pass. In each row at most $O(b)$ additional starts lie too close to the final vertex. Hence either $t=O((\ln a)^2)$ or at least half the positions incur the extra factor. Apply the Diophantine bound in §4 in the first case, and combine it with $r_t\gg t a^{-d'}$ in the second case. Taking $\epsilon=10^{-6}$ gives all three exponents.

## 7. What the exact computation decides

Run `python -B inverse/critical_origin.py --check`. For a start below $Y$ let $\phi(x)$ be zero if it never crosses, and otherwise the minimum over the ratios on the two sides of (3). With boundary value one at and above $Y$ it obeys
$$
 \phi(x)=\frac{3}{2^{e(x)}D(x)}\min(1,\phi(Sx)).
$$
The code assigns zero to paths trapped below $Y$ and propagates rational values backwards. A second calculation multiplies the factors going forward. It checks 17,280 complete starts and the first calculation checks the unit and passage conditions at 107,184 minimizing positions, including repetitions across choices of $D$. The arithmetic bounds on $p_2,p_3$ and sample exponents use only integer comparisons and rational inequalities.

Each entry gives $A_D(Y)$ followed by the number of passing units below $Y$. The first column takes $D=1$, the next two take (2) with $K=1$. The two local columns take $d=0.931$ and both extra tests (11), with $d_2=0.523$, $d_3=0.847$, using the indicated $K$ throughout. The band column keeps the local $K=2$ choices and additionally uses all three masks of §6.2 with $K=2$.

| $Y$ | Slope only | $d=0.95$ | $d=0.931$ | Local, $K=1$ | Local, $K=2$ | Band |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 31, 5 | 31, 5 | 31, 5 | 31, 5 | 55, 2 | 64, 0 |
| 256 | 31, 27 | 31, 27 | 31, 27 | 79, 22 | 79, 21 | 95, 15 |
| 1,024 | 31, 102 | 31, 102 | 31, 102 | 127, 95 | 127, 91 | 127, 90 |
| 4,096 | 383, 376 | 383, 376 | 383, 376 | 383, 376 | 383, 371 | 383, 365 |
| 16,384 | 703, 1,519 | 703, 1,519 | 703, 1,519 | 703, 1,517 | 703, 1,517 | 703, 1,513 |
| 65,536 | 703, 6,098 | 703, 6,098 | 703, 6,098 | 703, 6,097 | 703, 6,095 | 703, 6,093 |

The local test at $Y=4,096$ gives $\phi(667)\in[1.00889,1.00890]$ for $K=1$ and $[0.90883,0.90884]$ for $K=2$. The basic two choices of $d$ eliminate no extra units in this sample. Neither the transfer constant in (4) nor an onset for (9) can be inferred from these counts.

Under $3x-1$ the odd fixed point 1 has pure slope $3/2$. The positive-cycle argument for (7) fails there. Under $3x+5$ the odd fixed point 5 has slope $3/4$ and satisfies the prefix upper there, consistent with testing boundedness. The positive inversion needed in the trit proof for $+1$ is not automatic for $+5$. Finally, a planted rule $x\mapsto2x+1$ with a nominal division gap of two everywhere has no passing unit under (3) and escapes from one. It violates $x_t=x_0R_t/W_t$, so the extraction in (6) would be false for such labels.

The short-interval counts belong to the arithmetic of actual endpoint heights. Even an unbounded orbit growing at a sustained positive exponential rate would be compatible with the displayed lower bounds on the displacement. The unresolved issue in (7) is an upper bound along that individual orbit, including cases where it never returns close to the origin.

Mali's local literature search used “Collatz inverse parity density rational approximation critical digits powers of 2 3” and “Collatz divergent orbit irrational rotation log mantissa parity normality equidistribution”. The period-field statement and the prime-ratio example were checked against the linked primary sources. The order-within-an-octave comparison is limited to the three-line mechanical-word argument in §6.
