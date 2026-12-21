# A power bound for late exits that avoid every small origin

**Constructive upper on the stay table.** Let $X=2^k$, $N=X/32$, $L\ge3X$ and $T$ be the positive shortcut map. For $x=n+j$ in the overlapping table write $\tau(x)$ for its first exit above $L$, taking infinity when it stays forever. When $\tau$ is finite let $m(x)=\min_{0\le i\le \tau(x)}T^i x$. Set $\gamma=\log_2 3$, $\delta=1-H_2(1/\gamma)=0.05004447\ldots$.

For every $0<\epsilon<\delta$ and dyadic $2\le H\le X^{1/4}$,

$$
 \boxed{\quad
 \frac{\#\{(n,j): k<\tau(n+j)<\infty,\ m(n+j)\ge H\}}{XN}
 \ll_\epsilon H^{-\delta+\epsilon}.
 \quad}
 \tag{1}
$$

The constant does not depend on $k,H$ or $L$. The entire term here is removed without testing an orbit outcome. In particular one may take $H$ much smaller than any power of $\log X$. The price for that range is a use of [Tao's positive character majorant, equation (7.10)](https://arxiv.org/pdf/1909.03562#page=35) through the [short clock argument](../atg/tao-clock.md). An elementary proof suffices for $k\le H^{\epsilon/8}$. This is a paper bound, with no claim of effective small constants.

The remaining exits through **fixed smaller origins** are real obstructions. Section 4 shows that a single active odd unit origin has a positive coefficient even when its approach must avoid every smaller integer. The missing step is to rule out indefinite activation there. No conclusion on that step follows by discarding multiplicities.

[Lean late-exit criterion](../research/late.md) · [Prefix upper mask](binary-mask.md) · [Exact checks](minimum_tail.py) · [Data](minimum_tail.json) · [Handoff](handoffs/minimum-tail.json)

## 1. Localizing the minimum at a computable list

Write $Q_L(m)=1$ when the trajectory of $m$ first exits above $L$ before visiting a smaller integer. A repeat inside the cap before either event gives zero. The test terminates after at most $L$ transitions. For $k<\tau(x)<\infty$ and $m(x)<H$ one necessarily has $Q_L(m(x))=1$. Such a minimum is odd, since a positive even input drops immediately. A multiple of 3 can only have even predecessors, as the odd shortcut always gives a unit modulo 3. Thus if the minimum is a multiple of 3 the original input is $2^a m$ for some $a$. There are at most $2H$ such inputs anywhere in the window.

For every positive integer $m$ write $b_m=\lfloor\log_2 m\rfloor$. The following list depends only on $H$:

$$
 \mathcal M_H=\{m<H:\ m>1,\ (m,6)=1,\ \ T^i m\ge m\text{ for every }1\le i\le b_m\}.
$$

For $m<H$ all $b_m$ initial steps are inside the cap since $T^i m+1\le(3/2)^i(m+1)\le H^\gamma\ll X$. Thus the list contains every possible odd unit minimum except 1, which cannot be a minimum on an exiting path. There are

$$
 |\mathcal M_H|\ll H^{1-\delta}(1+\log H)^{-3/2}
 \tag{2}
$$

entries. Indeed in an octave $2^b\le m<2^{b+1}$ the parity string of length $b$ is uniform over the octave. On the stated test, its log slope $S_i=\gamma s_i-i$ satisfies $S_i\ge-b/(3m\ln2)\ge-1$ throughout. This follows by taking logs of the exact multiplicative formula, since all visited states are at least $m$. Under the tilt giving odd probability $1/\gamma$, split according to $j\le S_b<j+1$ for integers $j\ge-1$. The [three-piece first-passage proof](binary-mask.md#three-factors-of-the-square-root) bounds the tilted probability of each interval by $O((j+3)(1+b)^{-3/2})$. Use the lower barrier on the first piece and the upper barrier $j+2$ on the sums read backwards. The likelihood ratio is at most $2^{-\delta b-\lambda j}$ with $\lambda$ as there. Sum over $j$ and then over octaves.

## 2. The elementary part at a moderate starting height

Take $K\le H^{\epsilon/8}$, $U=2^K$ and $H\le 2^{K/4}$. For starts in any interval inside $[U/4,3U)$ use the cutoff $L\ge3U$. Count starts that survive the first $K$ steps and then exit without going below $H$. We bound their number by $O_\epsilon(U H^{-\delta+\epsilon})$. In the application to the original table, $K=k$ and $U=X$. Counting each address at most $N$ times then gives (1) in this range.

Use the following variation of [the first failed stage count](../rigidity/cut-flow.md#2-polynomial-cost-of-stopping-short), itself related to [the uniform first-entrance manuscript, §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72). No estimate from that manuscript is assumed.

* The first $K$ parities on $[1,3U]$ are fair. More than $0.58K$ odd departures cost $O(U\exp(-2(0.08)^2 K))$ starts. This is $O(U H^{-\delta})$ since $H\le2^{K/4}$ and $0.0128>(\delta\ln2)/4$. All other starts enter strictly below $R_0=2^{\lfloor0.93K\rfloor}$ by time $K$, using $0.58\gamma<0.93$ and $T^K x\le x3^{s_K}/2^K+(3/2)^K$.
* Choose $p<1/\gamma$ with $p>1/2$ and $1-H_2(p)>\delta-\epsilon/4$. Fix $\alpha$ with $\gamma p<\alpha<1$. From each dyadic threshold $R$ down to $H$, use $R'=\max(H,2^{\lfloor\alpha\log_2 R\rfloor})$. Take $z$ to be the first state strictly below $R$ in the original trajectory. If $z<R'$ the next stage is immediate. Otherwise use at most $v=\log_2 R$ steps. Total allowed time is $O_\epsilon(K)$.
* Among all $1\le z\le R$, the fraction with more than $pv$ odd departures is at most $R^{-\delta+\epsilon/4}$ by the binomial tail estimate. All others enter below $R'$ in the specified time for sufficiently large $H$. The fraction with an exit by that time is $O(R/L)$ by the [slope martingale](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once). The next-stage exceptions are the union of these two sets.

Count only the **first** failing stage. If the original input was $x$, its first entrance below $R$ was at time $t\le C_\epsilon K$ with $j$ odd departures. Then

$$
 x\le 2^t z/3^j
 =x\prod_{i<t,\ T^i x\ \mathrm{odd}}\left(1+\frac1{3T^i x}\right)
 \le x\exp(C_\epsilon K/(3R)).
$$

For fixed $t,z$ there are $O(1)$ choices of $j$ since $U/4\le x<3U$ and $K/R=o(1)$. For each, the number of possible $x$ is $O_\epsilon(1+KU/R)$. Thus across all times one exceptional landing costs $O_\epsilon(K^2 U/R)$ original starts. The relative cost summed over the descending dyadics is

$$
 O_\epsilon\left(K^2\left(H^{-\delta+\epsilon/4}+U^{-0.07}\right)\right)
 \ll_\epsilon H^{-\delta+\epsilon}.
$$

The count uses each true prefix through the stopping point. The starting law at a later stage is never assumed to be uniform. On all uncharged paths the visit below $H$ occurs before any exit, proving the elementary part.

## 3. Removing all dependence on the height of the initial window

Now $k>H^{\epsilon/8}$. Put $K=\lfloor H^{\epsilon/8}/4\rfloor$, $U=2^K$. We may assume $H$ sufficiently large in terms of $\epsilon$, so $H\le2^{K/4}$. Define $a(x)$ to be the indicator of reaching above $L$ before dropping below $H$, including time zero. It agrees across each edge leaving $[H,L]$ in the sense that $a(x)=a(Tx)$ for $H\le x\le L$, even if $Tx$ lies outside. In particular the local harmonic relation is available above $H$.

For $v>0$ let $D_a(v)$ denote its mean on integers in $[2^v,2^{v+1})$. For a random walk of independent steps $-1,\gamma-1$ with equal probability let $J$ be the positive overshoot below zero on its first strict descent. Thus $0<J\le1$. Define
$$
 \mathcal F_v(a)=\mathbb E\int_{v-J}^v D_a(w)\,dw.
$$

The [positive-integral estimates (2) and (4)](../rigidity/cap-flux.md#1-a-positive-integral-of-octave-means) give, for $s=k,k+1$,

$$
 2^{-s}\!\sum_{2^s\le x<2^{s+1}} a(T^{\lfloor s/4\rfloor}x)
 \ll_A \mathcal F_K(a)+K^{-A}.
 \tag{3}
$$

Here are the locality and cap checks for this use of those estimates.

* First use the delayed estimate at $s$ to bound by $C\mathcal F_{s/2}(a)+O_A(s^{-A})$. The delay is shortened to $O_A(\log s)$ steps in the local mean proof, discarding paths with large odd count at any intervening time. All retained states after the shortened delay and through the original delay exceed $2^{3s/4}$ by the elementary lower bound $Tz\ge z/2$. The upper cap condition used for shortening is valid also at $s=k+1$, since $L\ge(3/2)2^s$ and the retained states after the short delay are at most $2^{s+1}2^{-c\log s}+(3/2)^{s/4}<L$ eventually.
* Apply the positive-integral comparison from $K$ to $s/2$. Its error is $O_A(K^{-A}+\sqrt{2^{s/2}/L})$ after increasing the inverse-power exponent by one. The proof uses local progression comparisons only at scales $v\ge K-1$. The two matched paths there run for at most half the number of free binary digits, so even an all-even descent stays above $2^{v/2-O(1)}>H$. The initially prescribed progression after shortening the delay has only $O_A(\log s)$ imposed digits and the same lower bound with $v=s-O_A(\log s)$. In the downward stopping argument the scale walk stays at or above its initial level until the last move. Thus no use of invariance below $H$ enters (3).

The functional $\mathcal F_K$ averages intervals inside $[U/2,2U]$ with lengths at least $U/2$. The first $K$ steps there stay below $L$ automatically, since $k\ge4K$ and $(2U+1)(3/2)^K<L$. Section 2 therefore bounds $\mathcal F_K(a)$ by $O_\epsilon(H^{-\delta+\epsilon})$. Take $A>8\delta/\epsilon$ in (3). Every address counted in (1) has $a(T^{\lfloor s/4\rfloor}x)=1$ in its corresponding octave. Sum over the two octaves and use the multiplicity bound. This proves (1).


## 4. Each fixed origin has a positive coefficient

Let $B_{m,L}(x)$ indicate first arrival in $[1,m]$ at $m$ before any exit. Require an actual arrival. Let
$$
 w_{m,X,L}=\frac1{XN}\sum_{n,j} B_{m,L}(n+j)P_{k,L}(n+j),\qquad
 P_{k,L}(x)=\mathbf1_{\tau(x)>k}.
$$
A first arrival followed by the successful test $Q_L(m)=1$ forces an exit with minimum $m$. The converse holds at the true minimum. Therefore, if $\mathcal E$ denotes the normalized late count in [the formal criterion](../research/late.md),
$$
 0\le \mathcal E-\sum_{m\in\mathcal M_H}Q_L(m)w_{m,X,L}
 \ll_\epsilon H^{-\delta+\epsilon}.
 \tag{4}
$$
Indeed the events with $Q_L(m)=1$ are disjoint, and (1) plus $2H/X$ pays for all omitted cases.

**First-arrival lower bound.** For every fixed odd positive $m$ prime to 3 and all sufficiently large $X$, uniformly in $L\ge3X$,
$$
 w_{m,X,L}\ge c_m>0.
 \tag{5}
$$
Select $m+1$ distinct exponents $e\ge3$ solving $2^e m\equiv4\bmod 9$, possible since 2 generates the units modulo 9. Each $r_e=(2^e m-1)/3$ is an odd unit larger than $m$. Its odd successor is $m$, and all intervening even states are larger than $m$. For each $y\le m$ stop just before its first **positive-time** visit to $m$ or continue forever if none occurs. Its path meets at most one of the bridges $r_e$ in this segment. The same argument with $y=m$ handles every possible return to $m$. Thus at least one $r$ is missed by every entire path from $y\le m$.

Use the [positive predecessor construction inside the input bound](prefix-cap.md) at this fixed $r$. It gives at least $cX$ distinct inputs in $[X,2X)$ reaching $r$ inside $[1,2X]$, with $c>0$ independent of $X$. They then reach $m$ inside the cap when $X$ is sufficiently large. None can visit $[1,m]$ before reaching $r$, by the selection of $r$. The final segment gives first arrival at $m$. The next $k$ steps from $m$ stay under the cap for large $X$, since $(3/2)^k(m+1)=o(X)$. The prefix condition holds. Remove the first $\lfloor cX/2\rfloor$ integers of the octave. The remaining selected inputs have multiplicity at least $\min(N,\lfloor cX/2\rfloor)$, proving (5).

**Implication.** One may take arbitrarily slow $H\to\infty$ in (4). To get the needed vanishing error it suffices to show that each fixed $m$ on the list eventually has $Q_L(m)=0$. Indeed, first truncate at any large fixed dyadic $H$, then let the cap tend to infinity, then let $H$ grow. Conversely (5) forbids dropping one fixed $m$ for which $Q_L(m)=1$ for arbitrarily large $L$. In that case the path never returns at or below $m$ and is unbounded. This obstruction is exactly where the argument stops. The test $Q_L$ is monotone nonincreasing in $L$, and each rejection has a finite witness of descent or repetition. Uniform rejection of all such origins remains open.

## 5. Finite experiments and scope

Run `python -B inverse/minimum_tail.py --check`. The [integer data](minimum_tail.json) count exact minima by a terminating walk on the finite graph. At $k=8$ an independent loop over entries and possible first arrivals reconstructs the same event. At $k=16$, $H=16$ the denominator is $134{,}217{,}728$.

| Odd rule and cap | Late cells with minimum at least 16 | Late cells below 16 |
|---|---:|---:|
| $+1,\ 3X$ | 4,457,138 | 0 |
| $+1,\ 64X$ | 1,515,367 | 0 |
| $+1,\ 3X$, artificial exit at 5 | 4,457,138 | 74,084,023 |
| $+1,\ 3X$, artificial exit at 3 | 4,457,138 | 0 |
| $-1,\ 3X$ | 4,195,913 | 0 |
| $+5,\ 3X$ | 4,711,739 | 0 |

The plant changes the meaning of exit. It demonstrates how large the missed term can be in an argument that tests only states above $H$. The two other maps test the accounting. The asymptotic proof is for the positive $3x+1$ shortcut. Its use of positive predecessor counts in (5) is specific to that dynamics. The genuine $+1$ lists have sizes 20, 186, 1,930 and 6,158 at $H=256,4096,65536,262144$ respectively. The data include exact diagnostic cuts outside $H\le X^{1/4}$, for which (1) is not asserted here.

**Context.** Mali's local queries included “Collatz divergent orbits positive predecessor density tail common ancestor harmonic hitting probability” and “Collatz maximal excursion stopping time parity prefix exit masks”. Compare [Terras on stopping times](https://doi.org/10.4064/aa-30-3-241-252), [Krasikov–Lagarias on predecessor counts](https://doi.org/10.4064/aa109-3-4) and [Tao on almost bounded orbits](https://arxiv.org/abs/1909.03562). The estimate here uses their broader context, the exact cited character input and the cap comparisons above. It proves a power estimate for one component of a finite error and isolates a strictly positive coefficient for each remaining fixed potential origin. It gives no verification of perpetual boundedness.
