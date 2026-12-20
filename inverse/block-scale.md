# A sharp conditional threshold for variable block widths

**Paper result.** The [current copied-column upper bound](../research/anchors.md) has a natural extension to arbitrary real or dyadic column representatives, irregular block lengths and arbitrary even corrections. At rank $r\le N/16$ the sufficient squared-error scale for $r$ consecutive column groups is

$$
 XN\sqrt{(1+\log(N/r))/k},\qquad X=2^k,\quad N=X/32.
$$

Under the fixed-label pair input W, **little-oh** of this scale on one unbounded sequence suffices with any caps $L\ge3X$. The synchronization input gives **big-oh** at this scale by copying one column in each balanced group when $L\ge X\sqrt k$. In particular the exponent of the logarithm in the block width is the same on the two sides. There is also a summable version below without W.

This is an estimate for a specific class of approximations. Nothing here makes a rank bound alone imply that the columns lie in consecutive groups. The [free-rank threshold](relative-volume.md) addresses a different class. No little-oh construction at this accuracy is known.

[Exact checks](block_scale.py) · [Results](block_scale.json) · [Report](handoffs/block-scale.json) · [Earlier width-16 threshold](../rigidity/copy-threshold.md)

## 1. Statement including approximate constancy

Use the [true bit or finite bits](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps), with one label and common cap for all addresses at each scale. Write $H_{n,j}=f(n+j)$, $X\le n<2X$, $0\le j<N$. Take a decomposition

$$
 H=Z+G+E,\qquad G\in2\mathbb Z^{X\times N},
 \qquad \epsilon=\|E\|_F^2/(XN).
$$

There is no upper bound on the size or denominator of $Z$ in this statement. For an integer $2\le W\le N/16$ and each $1\le d\le W$ let

$$
 P_d=\frac1{XN}\min_{|S|\le N/8}
 \sum_{\substack{0\le j<N-d\\j\notin S}}\ \sum_{X\le n<2X}
 \operatorname{dist}(Z_{n,j+d}-Z_{n,j},2\mathbb Z)^2,\qquad
 \tau=\frac1W\sum_{d=1}^W P_d .
$$

Each exceptional set $S$ consists of whole offsets and can be chosen separately at each distance. Define

$$
 A_k=\sqrt{\frac{k}{1+\log_2 W}}\;(\epsilon+\tau).
 \tag{1}
$$

**One-sequence criterion.** Under the fixed-label pair law W and the cap and predecessor inputs described in §4, $\liminf A_k=0$ suffices. Here $L\ge3X$ is arbitrary at each scale. The cycle labels imply no nontrivial cycle, the stay labels imply no unbounded orbit and the true reaches-one labels give both.

**Summable criterion.** Without the pair law W, the same implications hold for $\sum_i A_{k_i}<\infty$ on a sequence $2k_i\le k_{i+1}\le8k_i$. For this version take uncapped labels or nondecreasing caps $L_{k_i}\ge X_i k_i$. It uses the [one-point transport argument](../rigidity/local-transport.md) and the [cap comparison](../rigidity/cap-flux.md). In particular $\sum_k A_k/k<\infty$ on all large scales suffices for these cap choices, by choosing a minimizing index in each $[4^i,2\cdot4^i]$.

**Blocks.** For any partition into at most $r$ consecutive groups, let the columns of $Z$ be equal modulo $2\mathbb Z$ within each group, allowing different centres in every row. Absorb any even differences into $G$ to obtain an ordinary rank bound $r$. Choose
$W=\min(N/16,\lfloor N/(8r)\rfloor)$. At distance $d$ at most $(r-1)d\le N/8$ offsets cross a boundary. Hence $\tau=0$. Since $W$ is comparable to $N/r$, (1) gives the asserted scale, including for adaptive centres and block lengths.

For comparison take $G=0$ and copy an initial column in each block of width at most $\lceil N/r\rceil$. The [balanced meeting estimate, (1)–(2)](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once) gives $\epsilon\ll\sqrt{(1+\log(N/r))/k}+X/L$ under its synchronization hypothesis. This uses a genuine construction and the existing upper estimate. The lower implication below is the new part.

## 2. Recovering changes from the original error

Take a fixed dyadic $B$, $Y=X/B$. For $1\le h$ with $2Bh\le W$ put

$$
 D(h)=Y^{-1}\sum_{Y\le n<2Y}|f(n+h)-f(n)|.
$$

Use the multiplier $a=B$ except when $Bn<X+N/4$, in which case take $a=2B$. Thus $m=an$ lies in $[X+N/4,2X+N/2)$ and $d=ah\le W$. Internal halving gives $f(m)=f(n)$, $f(m+d)=f(n+h)$. At least $N/16$ offsets $j$ remain with $0\le j<N-d$, $X\le m-j<2X$ and $j\notin S$ for the minimizing $S$ at $d$. Indeed the two endpoint regions allow at least $N/4-d$ offsets before removing $S$.

In row $i=m-j$ use that the distance of two binary values modulo 2 is either zero or one. Then

$$
 |f(n)-f(n+h)|\le 3\left(
 |E_{i,j}|^2+|E_{i,j+d}|^2+
 \operatorname{dist}(Z_{i,j+d}-Z_{i,j},2\mathbb Z)^2
 \right).
$$

For each fixed multiplier and distance, each of the three sums uses distinct positions as $n,j$ vary. Consequently

$$
 D(h)\ll B(\epsilon+P_{Bh}+P_{2Bh}).
 \tag{2}
$$

For $W\ge16B$, set $H_0=\lfloor W/(8B)\rfloor$. Averaging (2) gives

$$
 \frac1{2H_0}\sum_{h=1}^{2H_0}D(h)\ll_B \epsilon+\tau.
 \tag{3}
$$

The same bound holds for each $1\le h\le H_0$ with an additional $O(h/Y)$. Compare $f(n)$ and $f(n+h)$ through $f(n+t)$, average $H_0<t\le2H_0$, and move the base point in the second comparison by $h$. For $B=1$, even when $2\le W<16$, (2) controls $D(1)$ by $O(\epsilon+\tau)$. Thus for every $h\le Y$ and $B=1$, splitting a shift into pieces gives

$$
 D(h)\ll (1+h/W)(\epsilon+\tau)+O(h/Y).
 \tag{4}
$$

For the last step sum only over starts staying in the octave, costing at most $h/Y$ extra, so each intermediate start is counted in the corresponding $D$.

## 3. A block of logarithmic rotations for the price of one local comparison

Let $\gamma=\log_2 3$, $R$ be multiplication by 3 normalized into $[1,2)$ by a power of two, and $\mu(du)=du/(u\ln2)$. Write $F(u)=f(\lfloor Yu\rfloor)$. The following estimate uses only the [local mean formula (3)](../rigidity/local-transport.md#2-a-uniform-local-mean-identity), which in turn uses [the clock refinement](../atg/tao-clock.md) of [Tao's positive character majorant, equation (7.10)](https://arxiv.org/pdf/1909.03562#page=35).

For $W/B$ sufficiently large and $Y/L$ sufficiently small, both by absolute constants, we claim that for every integer $d\ge0$,

$$
 \|F-F\circ R^d\|_{L^1(\mu)}
  \ll_B \left(1+\frac{d}{\sqrt{\log_2 H_0}}\right)(\epsilon+\tau).
 \tag{5}
$$

**Step 1. A uniform overlap of local means.** Take $y=Yu$, $R^d u=\lambda u$, $\lambda=3^d2^{-s}\in(1/2,2)$. Put $I=[y,y+H_0)$ and $I'=\lambda I$. Denote the ordinary mean of $f$ on the integers of an interval by $m$. We will show

$$
 |m(I)-m(I')|\le 1/2\qquad
 (0\le d\le \sqrt{\log_2 H_0}/100).
 \tag{6}
$$

Set $b=\log_2 H_0$ and $t=\lfloor b/2\rfloor$. Here $0\le s\le\gamma d+1$, so $t-s\ge b/3$ for large $b$. Iterating the local mean identity for $t$ steps on the first interval and $t-s$ on the second gives

$$
 \begin{aligned}
 m(I)&=\mathbb E m(3^{J_t}2^{-t}I)+O(b^{-2}+\sqrt{Y/L}),\\
 m(I')&=\mathbb E m(3^{J_{t-s}+d}2^{-t}I)+O(b^{-2}+\sqrt{Y/L}),
 \end{aligned}
$$

where $J_i$ is binomial with parameters $i,1/2$. Indeed all intermediate interval lengths have base-two logarithm at least $b/2-1$, so the sum of the inverse-cube errors is $O(b^{-2})$. The normalized starting position is between 1 and 2 and the relative interval width is fixed throughout each iteration. Each cap error can be bounded by a constant times the minimum of one and the current scale divided by $L$. The square root of that ratio contracts in expectation by $(1+\sqrt3)/(2\sqrt2)<1$ per step. This proves the cap term without charging a constant per step.

The distance in total variation between the two binomial indices is at most

$$
 (s+d)\max_j\Pr[J_{t-s}=j]\le\frac{s+d}{\sqrt{t-s+1}}.
$$

Indeed write $J_t=J_{t-s}+J'_s$ with independent terms. The variation cost of shifting a unimodal integer law by one is its largest atom. The bound on the central binomial mass follows by induction using the ratio $(2n+1)/(2n+2)$ from $2n$ to $2n+2$ trials, with the same maximum at $2n+1$ as at $2n+2$. The displayed bound is below $1/4$ for large $b$. Taking $b$ large and $Y/L$ small proves (6). The mean error only needs to be below a **fixed** threshold.

**Step 2. Using binary values.** If $F(u)\ne F(R^d u)$, (6) implies

$$
 |F(u)-m(I)|+|F(R^d u)-m(I')|\ge1/2 .
$$

Each interval has at least $H_0/2-1$ integers at distances between zero and $2H_0$ to the right of the floor of its left endpoint. Under $\mu$, either floored endpoint has atoms at most $2/Y$, since $R$ preserves $\mu$. Integrating the two deviations and using (3) bounds the disagreement probability by $O_B(\epsilon+\tau)$. No step here treats the two labels as independent. This proves (5) for the short range of $d$. For arbitrary $d$, telescope in blocks of length $\lfloor\sqrt b/100\rfloor$ using the invariant measure.

The square root of the logarithm of the window width comes from comparing **two lengths of the same binomial walk**. Iterating the one-step rotation estimate alone would lose this factor.

## 4. One sequence under W

The external hypothesis here is exactly [W (3) as stated in the earlier width-16 test, with its erratum and status](../rigidity/copy-threshold.md#3-explicit-external-inputs-and-prior-work). We also use the [positive predecessor theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L6-L9) and, for the finite labels, the [bounded-target cap estimate (6)](../rigidity/copy-threshold.md#4-avoiding-any-uniformity-claim-for-moving-labels). W is a manuscript assumption. The earlier derivation applies W only to three fixed sets, never to labels changing with $k$.

Suppose the relevant conclusion fails. The [polarization and cap argument](../rigidity/copy-threshold.md#5-proof-of-the-proposition) gives a fixed sufficiently large dyadic $B$, an integer $d=O(\sqrt k)$ at each scale and a constant $c>0$ such that

$$
 \|F-F\circ R^d\|_{L^1(\mu)}\ge c
 \tag{7}
$$

for all large $k$. Indeed take the two disjoint hitting sets of 1 and of an odd unit on a nontrivial cycle or unbounded orbit. Both have positive density. W applied to them and to their union forces a fixed positive probability of opposite hitting sets for the two scaled addresses. For bounded targets the fraction affected by earlier cap exits is $O(Y/L)+o(1)$, uniformly in $L\ge3X$. The addresses used there are obtained from a uniform variable in $[1,4/3]$ and its $R^d$ translate. The first law has bounded density relative to $\mu$. Increasing $B$ once ensures the cap restrictions of (6) too.

Along any proposed sequence with $A_k\to0$, pass to a subsequence with $W\to\infty$ or bounded $W$. In the first case (5) is $O_B(A_k)$ for the stated $d$, contradicting (7). In the second case use $D(1)$ with $B=1$ in (4) for the original octave. The [single-step rotation estimate](../rigidity/copy-threshold.md#2-two-deterministic-estimates) there costs $O(\epsilon+\tau+1/X)$. The lower profile $F(u)$ agrees with $f(\lfloor Xu\rfloor)$ up to $O_B(\epsilon+\tau+1/X)$ in mean, by doubling the lower address and charging the fewer than $B$ unit shifts. Telescope $O(\sqrt k)$ times to contradict (7) again.

In particular this recovers the earlier width-16 implication for **any** adaptive centre in each block, even after including arbitrary even corrections. It adds the full width dependence and the allowance for small residual variation outside the removed offsets. The finite bits imply the official statements by restoring the ordinary even values skipped by shortcuts, as in [the Lean targets](../lean/ATG/Targets.lean). The proof of (1) here is on paper.

## 5. Summable version without W

Use the original octave $B=1$, $Y=X$, and write $F_k$ for its step profile. For $L_k\ge Xk$, (5) for sufficiently large $W$ and the unit-step argument for bounded $W$ give, uniformly in $W$ and integers $j$,

$$
 \|F_k-F_k\circ R^j\|_1
 \ll \left(1+\frac{|j|}{\sqrt{1+\log_2 W}}\right)(\epsilon+\tau+1/X).
 \tag{8}
$$

Take $2k\le l\le8k$. Use the [short-interval transport proof, §§3–4](../rigidity/local-transport.md#3-shortening-the-delay-and-transporting-the-mean) with the following modifications. These details ensure that the wider comparisons are paid for at their actual scale.

1. Smooth the higher profile on intervals of normalized length $h_0=M/X$, $M=k^{1/4}$. Start with the actual high label without a delay. Its initial cap ratio is at most $1/l$. The stopped scale walk with increments $-1,\gamma-1$ lands at $w\in(k-1,k]$. The convex drift bound and square-root cap contraction in the cited proof give total cost $O((\log k)^{-3}+k^{-1/2})$. With $J$ the number of upward steps to landing and $m=\lfloor(l-k)/(2-\gamma)\rfloor$, that proof gives $\mathbb E|J-m|\ll\sqrt k$. The normalized landing map is $R^J$.
2. At landing double the lower addresses into the original octave. The integrated cost of switching between the two caps on this octave is $O(p_{k,l}+1/k)$, where $p_{k,l}$ is the mean difference with **both** labels delayed by $\lfloor k/4\rfloor$ steps as in [cap summability (5)](../rigidity/cap-flux.md#2-changing-the-cap-at-a-delayed-date). Indeed inserting and removing this delay costs $O(1/k)$ by the first-prefix slope martingale on the full octave at either cap. The normalized addresses have integrated masses $O(1/X)$ as in the transport proof. Along the stated sequences the delayed costs are summable by that result.
3. The landing interval has length between $M/2$ and $M$. Except for a normalized boundary strip of size $O(h_0)$, each sampled address after normalization lies at an integer displacement between zero and $2M+2$ from $\lfloor X R^J u\rfloor$. Each displacement has weight at most $O(1/M)$ at a fixed $u$, since at most a bounded number of addresses can give it. Integrating and using (4) costs
$$
 O\big((1+M/W)(\epsilon+\tau)+M/X\big)=O(A_k+M/X).
$$
The last inequality uses $W\le N$ and $\sqrt{1+\log_2 W}/W=O(1)$. Replacing $R^J$ by $R^m$ costs $O(A_k+\sqrt k/X)$ by (8).
4. To remove the smoothing use that $F_k\circ R^m$ is binary. Its absolute difference from the higher mean is the mean of the absolute differences. Moving the lower argument by $t\in[0,h_0]$ before the rotation costs the same order as in step 3. Indeed $R^m$ has at most one wrap and slopes in $[1/2,2]$. Outside the strip of that wrap the displacement is at most $2M+2$ integer steps, with weight $O(1/M)$ per displacement after averaging over $t$.

Thus the unsmoothed profiles satisfy

$$
 \|F_l-F_k\circ R^m\|_{L^1(\mu)}
 \ll A_k+p_{k,l}+(\log k)^{-3}+k^{-1/2}.
$$

The right side is summable on the proposed sequence. As in [the conclusion of the transport proof](../rigidity/local-transport.md#5-from-transport-to-the-official-statements), the successively rotated profiles have a binary $L^1$ limit. Equation (8) makes it invariant under the irrational rotation, hence constant by Fourier expansion. Under failure the [capped predecessor count](prefix-cap.md) forces positive proportions of both colours, a contradiction. The uncapped case has zero cap and switching costs.

## 6. First constructive test and failure conditions

For the original integral copies at width $w$, a squared error $o(XN\sqrt{\log(2w)/k})$ would settle the corresponding step under W. The first diagnostic is the fraction of unequal terminal labels after conditioning on a missed balanced meeting. With $L/(X\sqrt k)\to\infty$, a vanishing conditional fraction, averaged over all compared offsets, would suffice by the upper estimate and the cap term. The same test with the weighted summability in §1 avoids W. Neither estimate is known. For $w$ comparable to $X^\delta$ with fixed $0<\delta<1$ the one-sequence target is simply $o(N)$ norm. Using narrower blocks to lower that norm changes the required scale in (1).

The [checker](block_scale.py) verifies (2) on actual finite labels, signed and shifted controls, an adaptive partition with dyadic centres, large even corrections and a perturbation outside the block model. It checks the binomial overlap and the exact finite arithmetic of the variation test. A defect at 3 does not supply two opposite positive proportions. A defect at 5 supplies them but is invisible to arguments restricted to sufficiently high edges. For $3x+5$, divisibility by 5 is a periodic invariant, and the progression estimate in the local mean argument is unavailable in its stated positive-shift form. A low global rank alone gives no reason for $\tau$ to be small.

Run `python -B inverse/block_scale.py --check` for the [saved results](block_scale.json). At $X=2048$, $N=64$, $W=4$, the two-block approximation chooses among five cuts, rounds row means to sixteenths and cancels multiples of $2^{100}$ separately in the two blocks. At $L=3X$ the positive stay bit chooses cut 16 with $\eta^2=473647/16$, and the negative-shift cycle bit chooses cut 32 with $\eta^2=54899/2$. Avoidance of 3 costs 63 despite its sparse exception. An alternating perturbation by $1/16$ yields $\tau=27/4096$ on all eight controls. The checker verifies the position-by-position inequality before the normalized estimate. Ten exact binomial overlaps include the two possible normalizations of both $d=1,t=5000$ and $d=2,t=20000$.

Mali's public corpus query “Collatz arithmetic progression short intervals synchronization local variation density” was checked against the actual hypotheses. The mathematical inputs used here are the ones linked above. In particular a basin-density result by itself would not yield the two-address event (7).
