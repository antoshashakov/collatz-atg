# How many first-exit values carry the late mass?

**Paper result for boundedness.** A power bound holds for the part of the actual late-exit count carried by small individual exit probabilities. A second, positive distribution with rational weights compares the remaining mass across arbitrary increasing caps. The total error in that comparison is summable even after taking a fractional power. This leaves a problem about large individual probabilities and the real transitions at their exit values.

[Formal late test](../research/late.md) · [Positive integral](cap-flux.md) · [Arithmetic checks](checks/exit_atoms.py) · [Data](evidence/exit_atoms.json) · [Atom bound](handoffs/exit-atoms.json) · [Absorption and merging](handoffs/exit-charges.json)

## 1. The upper bounds

Take $X=2^k$, $N=X/32$, $L\ge3X$. Use $T(2m)=m,\ T(2m+1)=3m+2$. Write $\tau_L(x)$ for the first date with $T^i x>L$, allowing infinity. Let $F_L(x)=T^{\tau_L(x)}x$ for finite exit and put $F_L(x)=0$ otherwise. In particular $F_L(x)=x$ above the cap. For each $y>L$ set
$$
 \lambda_k(y)=\frac{\#\{(n,j):k<\tau_L(n+j)<\infty,\ F_L(n+j)=y\}}{XN},
 \qquad X\le n<2X,\quad 0\le j<N.
$$
The sum $\Lambda_k=\sum_{y>L}\lambda_k(y)$ is precisely the normalized squared residual of [the late test](../research/late.md). We call the mass at one integer an atom. Our second measure $\mu_k$ is the law of $F_L$ on a rationally weighted interval around $2^{\lfloor9k/10\rfloor}$, including outcome zero. Its construction is in §2. Write $R_k=1-\mu_k(0)$.

Use the binary entropy $H_2$ and the two exponents
$$
 h=H_2(\log_3 2)=0.9499555\ldots,\qquad
 \rho=H_2(p_*)=p_*\log_2 3=0.9653844\ldots,\quad 1/2<p_*<1.
$$
Write $\gamma=1-h$ and $\sigma=1-\rho$. The latter threshold also appears in [the aligned network](../atg/aligned-network.md). Uniformly in the cap, for every $0<t\le1$ and $\epsilon>0$,
$$
 \boxed{\begin{aligned}
 \sum_{0<\lambda_k(y)\le t}\lambda_k(y)&\ll_\epsilon t^{\sigma-\epsilon},\\
 \sum_{y>L:\ \mu_k(y)\le t}\mu_k(y)&\ll_\epsilon t^{\gamma-\epsilon}.
 \end{aligned}}\tag{1}
$$
All comparisons use the actual multiplicities. In particular the sums $\sum_{y>L}\lambda_k(y)^p$ are uniformly bounded for $p>\rho$, and $\sum_{y>L}\mu_k(y)^p$ for $p>h$. This follows by summing dyadic mass bands.

For **every** subset $E$ of the integers above the cap, even one chosen after seeing all the probabilities, we have
$$
 \lambda_k(E)\le C\mu_k(E)+O_A(k^{-A})\qquad(A>0). \tag{2}
$$
At two dates $l>k$ with $L_l\ge L_k$, propagate old outcomes by $U_{k,l}(0)=0,\ U_{k,l}(y)=F_{L_l}(y)$ for $y>L_k$. Then
$$
 \boxed{\quad\|\mu_l-(U_{k,l})_*\mu_k\|_1\ll_A k^{-A}.\quad} \tag{3}
$$
This holds uniformly in the separation between dates. It controls the full finite distribution. In particular $R_l\le R_k+O_A(k^{-A})$. Neither this fact nor (1) proves that a single large atom vanishes.

The paper proofs use [the local mean comparison](local-transport.md#2-a-uniform-local-mean-identity) through [the positive integral](cap-flux.md#1-a-positive-integral-of-octave-means). The input to the comparison is [a clock estimate deduced from Tao (7.10)](../atg/tao-clock.md). There is no assumption about a pair of trajectories, their independence or the relative frequencies of massive exit values.

## 2. Rational sources and a positive comparison of arbitrary exit sets

Use the descending walk in [the positive integral](cap-flux.md#1-a-positive-integral-of-octave-means). An independent step is $-1$ or $\log_2 3-1$ with equal probability. At first passage below 0 at time $\tau$, let $H_*$ be the amount below 0. It lies in $(0,1]$. For integer $v\ge1$ put $Y=2^v$. For each positive integer $x$ give it the nonnegative weight
$$
 w_v(x)=\mathbb E\!\left[\mathbf1_{\tau\le v}
 \left(\frac1{\max(Y2^{-H_*},x/2)}
             -\frac1{\min(Y,x)}\right)_+\right]. \tag{4}
$$
The support lies in $[Y/2,2Y)$, $w_v(x)\le2/Y$, and $Y2^{-H_*}=Y3^a/2^\tau$ where $a$ is the number of upward choices through $\tau$. Thus all arithmetic in (4) is rational. Normalize by $W_v=\sum_x w_v(x)$ to get a probability $\pi_v$. Define $\mu_k=(F_L)_*\pi_v$ with $v=\lfloor9k/10\rfloor$.

For any $0\le g\le1$ invariant on internal edges up to $L$, integration gives
$$
 \sum_x w_v(x)g(x)
   =(\ln2)\mathcal F_v(g)+O(r^v),
 \qquad r=\frac{1+\sqrt3}{2\sqrt2}<1. \tag{5}
$$
Indeed replace the integer count in the octave-mean denominator at level $s$ by $2^s$, with error $O(1/Y)$ over $v-1\le s\le v$. Integrating $(\ln2)2^{-s}$ where $s\in[v-H_*,v]$ and $2^s\le x<2^{s+1}$ gives the positive part in (4). Truncating the ladder loses at most $\Pr(\tau>v)\le r^v$. In particular $W_v=(\ln2)\mathbb E H_*+O(r^v)$ with limiting value at least $(\ln2)/2$. For $1\ll u\le v$ this proves
$$
 \left|\pi_v(g)-\pi_u(g)\right|
  \ll_A u^{-A}+\sqrt{2^v/L} \tag{6}
$$
by [the derivative estimate (2)](cap-flux.md#1-a-positive-integral-of-octave-means).

For any outcome set $E$, $g(x)=\mathbf1_{F_L(x)\in E}$ is internally invariant. Every late start counted on the left of (2) has $g(T^{\lfloor k/4\rfloor}x)=1$. Bound the Hankel multiplicity by $N$ and count over $[X,2X)$ and $[2X,4X)$. The [delayed-average bound (4)](cap-flux.md#2-changing-the-cap-at-a-delayed-date) applies on both, with the same delay and cap up to constant factors. For the second interval its exponent has increased by one, and the proof using the shortened clock $C_A\log_2 k$ still gives $2^w/L\ll_A k^{-2A-4}$ on the retained words. This gives an upper of $C\mathcal F_{k/2}(g)+O_A(k^{-A})$. Use (5) and the derivative estimate between $k/2$ and $v$. Since $2^v/L\ll2^{-k/10}$, this proves (2).

For (3), the deterministic identity $F_{L_l}=U_{k,l}\circ F_{L_k}$ holds at every start. Apply (6) to the indicator of **any** subset of the new outcomes at cap $L_l$, using the old and new source exponents. The implicit constants are independent of the indicator. Taking the supremum over the subset gives half the displayed $\ell^1$ distance. No factor counting the number of possible exits is lost. In particular the change-of-source loss in absolute escape mass is summable, with no control yet on the loss through absorption.

## 3. Replacing the source by actual low exits

For a dyadic $B\ge2$ write
$$
 \mathcal E_L(B)=\{F_L(z):1\le z\le B,\ F_L(z)>0\}.
$$
For $B\le L$ we have
$$
 \#\mathcal E_L(B)\ll B^h+B^2/L. \tag{7}
$$
Choose the least such $z$ producing each exit. Before the exit its path stays at or above $z$, since an earlier smaller value would produce the same exit. In an octave $R\le z<2R$ use $a=\log_2 R$ steps. The number exiting within $a$ is $O(R^2/L)$ by the [prefix slope martingale](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once). If $L<4R$ this follows by counting the whole octave. Otherwise the additive intercept is at most $(3/2)^a\le R$ and crossing needs slope at least $L/(4R)$. For the rest, $T^a z\ge z$ forces $3^s/2^a\ge1-(3/4)^a$ with $s$ the odd count. For large $a$ this requires $s\ge a\log_3 2-O(1)$. The parity bijection and the Bernoulli tilt with parameter $\log_3 2$ give $O(R^h)$ words, also valid after adjusting the constant at small $a$. Sum over dyadic $R\le B$.

Let $v=\lfloor9k/10\rfloor$, $Y=2^v$ as above. Uniformly for dyadic $2\le B\le2Y$ and fixed $\epsilon>0$,
$$
 \mu_k(\{y>L\}\setminus\mathcal E_L(B))
       \ll_\epsilon B^{-\gamma+\epsilon}. \tag{8}
$$
The size of the original source does not appear on the right. The proof first limits the logarithm of the starting scale, then uses the real integer first-entrance count.

**First-entrance count.** Start in $[D/2,2D)$ with point probabilities $O(1/D)$, where $D$ is dyadic, $D\le Y$ and $B\le 2D$. For any $\delta>0$ there is a clock $J\ll_\delta\log(2D)$ such that, if $B\gg J$, the mass that exits before entering $[1,B]$ or has still done neither by $J$ is at most
$$
 C_\delta J^2(B^{-\gamma+\delta}+D/L). \tag{9}
$$
Here are details to make the dependence on $D$ explicit. Use [the first failed stage argument](cut-flow.md#2-polynomial-cost-of-stopping-short), with the counting idea of [the first-entrance manuscript, §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72). Start with $R=2D$ and replace $R$ by $R'=\max(B,2^{\lfloor\alpha\log_2 R\rfloor})$, choosing $1/2<p<\log_3 2$ and $p\log_2 3<\alpha<1$ with $1-H_2(p)>\gamma-\delta$. A stage succeeds on a descent below $R'$ within $\log_2 R$ steps before exit. For large $R$, a word with at most $p\log_2 R$ odd steps lands below $R'$ because the endpoint is at most $R^{p\log_2 3}+R^{\log_2(3/2)}$. Thus there are $O_\delta(R^{1-\gamma+\delta}+R^2/L)$ possible bad starting sites in $[1,R]$, including the early exits as in (7). The total clock is bounded by the sum of a geometric series.

Charge only the first failed stage. At a later stage the first landing $z$ below $R$ has $R/2\le z<R$. With $t\le J$ the first-landing time and $s$ the odd count before landing, the original start $x$ satisfies
$$
 x\le 2^t z/3^s
 =x\prod_{\substack{i<t\\ T^i x\ {\rm odd}}}
      (1+1/(3T^i x))
 \le x\exp(J/(3R)).
$$
For fixed $t,z$ this allows a bounded number of $s$ since $x\in[D/2,2D)$ and $J/R$ is bounded. Each permits $O(1+JD/R)$ integers $x$. Over all $t$ this is $O(J^2D/R)$ starts, also enough at the first stage. Sum the bad-site estimates over the distinct dyadic $R$ and use the bound on point probabilities to obtain (9). This uses no independence after stopping.

**A smaller source if needed.** Take $0<\delta<\min(\epsilon/4,\gamma/4)$ and $u=\min(v,\lfloor B^\delta\rfloor)$. For large $B\le2Y$ we have $B\le2^{u+1}$. If $u<v$, apply (6) to the indicator of precisely the bad outcomes in (8). The change of source costs $O_A(u^{-A}+\sqrt{Y/L})$. Take $A\delta>\gamma$. The second term is $O(B^{-1/18})$ since $Y\le X^{9/10}$ and $B\le2Y$. This saves more than $B^{-\gamma}$. If $u=v$ there is no cost.

Use (9) with the point probabilities of $\pi_u$, $D=2^u$ and $J\ll_\delta B^\delta$. This is why the potentially large factor $J^2$ is harmless. The bound is $O_\epsilon(B^{-\gamma+\epsilon})$, since $D/L\le Y/L\ll B^{-1/9}$. Any path that first visits $[1,B]$ before exiting has its positive final outcome in $\mathcal E_L(B)$. This proves (8).

Finally take $B$ equal to the smaller of $2Y$ and the least dyadic at least $1/t$, using at least 2. At $B=2Y$ all positive outcomes are covered exactly. In all cases $B^2/L\ll B^{8/9}\ll B^h$. By (7) at most $O(B^h)$ atoms lie in the list, so the mass from those at most $t$ is $O(tB^h)\ll t^\gamma$. Together with (8) this proves the second bound of (1).

## 4. Returning to the original Hankel weights

Two direct estimates cover atom sizes too small for an additive $O_A(k^{-A})$ error. Put $R_0=2^{\lceil\rho k\rceil}$. For sufficiently large $k$ the following hold.

* The set of possible values $T^k x$ from the full input window has size $O(X^\rho)$. Indeed the words with at least $p_* k$ odd inputs have at most $O(X^\rho)$ starts by binomial tilting on full periods enclosing the interval. All remaining endpoints are at most $3X^\rho+(3/2)^k$. The positive exit, when late, is a function of that endpoint. Thus the number of positive $\lambda_k$ is at most $O(X^\rho)$.
* The number of original starts still above or at $R_0$ at time $k$ is $O(X^\rho)$. The slope bound gives at least $p_* k-O(1)$ odd departures at such a start. Only these starts can fail to visit below $R_0$ by time $k$.

For a late exit the path has stayed inside through this first visit. If $k\ll B\le R_0$ is dyadic, repeat (9) **from the first visit below $R_0$**, charging all bad sites back to the original interval. The incoming $x$ now lies in $[X,3X)$ and the total clock through the later stages is $O_\delta(k)$. The first-landing product bound used in (9) applies with this enlarged clock since the entire path before every first landing below $R$ is still at least $R$. The original multiplicity divided by $XN$ is at most $1/X$ per integer. Thus
$$
 \lambda_k(\{y>L\}\setminus\mathcal E_L(B))
 \ll_\delta k^2(B^{-\gamma+\delta}+X^{-\sigma}), \tag{10}
$$
using $R_0/L\ll X^{-\sigma}$. At $B=R_0$ only the second initial count is needed.

For $t\le X^{-1}$ the support bound gives $O(tX^\rho)\ll t^\sigma$. For $t>X^{-1}$ put $0<\delta<\min(\epsilon/5,\sigma/5)$. If $1/t\le k^{1/\delta}$, (2) and (8) bound the mass outside $\mathcal E_L(B)$ for the least dyadic $B\ge1/t$ (at least 2) by $O_\delta(t^{\gamma-\delta})$, choosing $A$ large enough. Inside that list the small atoms cost $O(tB^h)$ by (7) since $B$ is at most polynomial in $k$.

Otherwise take $B$ to be the smaller of $R_0$ and that dyadic. Then $k\le t^{-\delta}$, $B\gg k$ and $X^{-\sigma}\le t^\sigma$. The right side of (10) is $O_\epsilon(t^{\sigma-\epsilon})$ when $B<R_0$, and the second initial count gives the same conclusion for $B=R_0$. The cost inside the list is
$$
 O(tB^h+tB^2/L)\ll t^\gamma + X^{-\sigma},
$$
since $tB\le2$ and $B\le R_0$. This proves the first bound in (1).

See also [the minimum-tail method](../inverse/minimum-tail.md) for a complementary reduction retaining the first visit to each genuine low origin. A subsequent [overlap of two parity windows](../inverse/overlap-tail.md) improves the exponent for the original $\lambda_k$ to $0.041$. The stronger exponent for $\mu_k$ remains useful when transferring between caps.

## 5. What remains after small atoms have been removed

One constructive consequence, for any $\epsilon\in(0,\sigma)$, is
$$
 \boxed{\quad
 \Lambda_k\ll_\epsilon
   \left(\max_{y>L}\lambda_k(y)\right)^{\sigma-\epsilon},
 \qquad
 \Lambda_k\ll_\epsilon
   \left(\max_{y>L}\mu_k(y)\right)^{\gamma-\epsilon}
        +O_A(k^{-A}).\quad} \tag{11}
$$
Take the maximum as zero for empty positive support. A vanishing upper for either largest atom along any unbounded sequence of exponents with $L\ge3X$ would imply `noDivergentOrbit` by [the formal late test](../research/late.md). A single exit at an exact integer matters here. Upper estimates on the number of possible exit integers alone have the wrong direction.

There is also a smaller **finite comparison** to try. Choose any nondecreasing schedule of caps $L_k\ge3X$ and fix $h<p<1$. Write
$$
 C_k=\sum_{y>L_k}\mu_k(y)^p .
$$
Charge an atom if it is absorbed at the next cap, meaning $U_{k,k+1}(y)=0$. For each group propagated to a common positive $z$, charge all but one largest atom of the group. Ties may be resolved arbitrarily. Let $J_k$ be the total of $\mu_k(y)^p$ over charged atoms. Then
$$
 C_{k+1}\le C_k-(2-2^p)J_k+O_{p,A}(k^{-A})
 \qquad\text{for every } A>0. \tag{12}
$$
In particular $\sum_k J_k<\infty$, including $p=19/20$. This is a bound in the direction of **small** total charge. A proof needs a further arithmetic input forcing enough charge when the remaining mass is positive.

Indeed, merging two positive masses $a\ge b$ decreases the sum of their $p$-powers by at least $(2-2^p)b^p$ by concavity. Merge into a largest atom first. Absorption pays the whole $p$-power. To control the change of source let $a_y$ be the propagated masses and $b_y$ the next actual masses. For $h<q<p$ both $q$-sums are uniformly bounded by (1) and subadditivity under propagation. By Hölder's inequality with $\theta=(p-q)/(1-q)$,
$$
 \sum_{y>L_{k+1}}|a_y^p-b_y^p|
 \le\sum_y |a_y-b_y|^p
 \le \left(\sum_y |a_y-b_y|\right)^\theta
      \left(\sum_y |a_y-b_y|^q\right)^{1-\theta}.
$$
Use (3) with a larger power. This proves (12). It also works for jumps across arbitrary increasing subsequences, using the old exponent in the error.

**Open test.** For example it suffices to exhibit nonnegative $\alpha_k$ with $\sum_k\alpha_k=\infty$ and
$$
 J_k\ge\alpha_k C_k-e_k,\qquad
 \sum_k (e_k)_+<\infty. \tag{13}
$$
Then $\liminf C_k=0$, and $\Lambda_k\le C R_k+O_A(k^{-A})\le C C_k+O_A(k^{-A})$ implies boundedness. For the test one can count only absorptions or mergers **actually witnessed** within a chosen number of additional steps from each old exit. A merger before leaving the larger cap either leads to a common positive outcome or to absorption, in either case paying the stated amount for all but a largest mass. The arithmetic of the inputs matters since one heavy trajectory could persist at every cap. The estimates above permit that possibility.

The kernel and list are explicit. At fixed $k$ the first descending words in (4) can be counted by a recurrence on the date and odd count. This uses $O(k^2)$ integer updates. There are $O(Y)$ initial sources, and a traversal of the graph up to the larger cap computes all the outcomes and transitions in $O(L_{k+1})$ word operations. Evaluating (4) uses $O(kY)$ rational operations since only one odd count is possible at a given descending date. Denominators can be large. These are operation counts. They give no bound on the bit length of a common denominator. Formula (13) compares actual integer outcomes, with no prescribed clock for their later paths.

## 6. Arithmetic replay

From the repository root run `python rigidity/checks/exit_atoms.py --check`. This compares all late totals with [the previous matrix counts](../evidence/late.json) and verifies propagation under cap doubling at every source. For small integer denominators in the replay, replace each $w_v(x)$ by $2^{-4v}\lfloor2^{4v}w_v(x)\rfloor$ before normalizing. This changes the normalized source in $\ell^1$ by $O(2^{-3v})$ by (5) and the support bound. The rounded point masses are at most a fixed multiple of the original ones. Thus (1) through (3) and (12) retain the same exponents. The checker uses integer powers to enclose each $p=19/20$ power to width $10^{-12}$. It verifies the finite merging and absorption decrease using $2-2^p>1/16$ before switching the source. The two successive source laws need not be close on these small instances.

At $k=14$, $X=16384$, $N=512$, the late columns below are **cell counts**. The column marked small counts all cells whose exit value occurs on at most $N$ cells, so its atom has mass at most $1/X$. The source columns count distinct positive outcomes for the rounded $\mu_k$.

| Shortcut and cap | Late | Distinct exits | Largest atom | Small | Source atoms | Absorbed | Other charged mergers |
|---|---:|---:|---:|---:|---:|---:|---:|
| $+1,\ 3X$ | 350896 | 59 | 83937 | 6845 | 111 | 55 | 8 |
| $+1,\ 64X$ | 112990 | 42 | 22016 | 7680 | 3 | 1 | 0 |
| $+1,\ 3X$, plant 5 | 4980596 | 60 | 4629700 | 6845 | 112 | 3 | 60 |
| $-1,\ 3X$ | 408882 | 57 | 118191 | 10240 | 109 | 54 | 7 |
| $+5,\ 3X$ | 316830 | 57 | 35840 | 4608 | 111 | 4 | 57 |

The artificial terminal assigns a persistent extra outcome to hitting 5. In this row that outcome counts as a positive exit for reporting. It can collect nearly all the late mass in **one** atom, while the small atom count is identical to the genuine row. This terminal violates internal invariance across the outgoing edge of 5. The controls check the finite accounting only. At $k=12$ and cap $64X$ the genuine row has just one source exit value, with no absorption or merger at the next cap. A cut comparison cannot assign positive loss on every instance without qualification.

## 7. Limiting fractional mass and the signed cap comparison

[Fractional mass handoff](handoffs/component-fractional.json)

The preceding kernel gives a quantitative improvement to [the cap-growth estimate (4)](../atg/cap-growth.md#2-what-is-proved) for boundedness. Write $\mathcal C$ for the countable set of true meeting classes of positive shortcut orbits, and $d_i$ for the density of class $i$. Use [the one-point existence argument](../atg/cap-profile.md#2-density-and-finite-parity-information). Let $D$ denote the subset of classes with unbounded trajectories. Then
$$
 \boxed{\quad
 \sum_{i\in\mathcal C} d_i^p<\infty,\qquad
 \lim_{k\to\infty}\sum_{y>L_k}\mu_k(y)^p=\sum_{i\in D}d_i^p
       \quad (p>h).\quad} \tag{14}
$$
These limits require only $L_k\ge3X$. The limiting equality need not have a known convergence rate.

To see this, push $\pi_v$ directly to the true meeting classes. For every subset of those classes its indicator is invariant on all edges. Taking $L=\infty$ in (6) gives an $\ell^1$ Cauchy sequence of laws with error $O_A(v^{-A})$ to its limit. For each class of density $d_i$, the normalized weights (5) give limit $d_i$ because all the octave averages entering the integral converge to $d_i$. Thus $\sum_i d_i=1$, also for a countable partition.

The true-class masses at any fixed $v$ have uniformly bounded sums of $p$-powers for $p>h$. Run (7)–(8) directly on the true classes. The least member never drops below itself, giving at most $O(B^h)$ classes meeting $[1,B]$. In (9) allow no upper cap, and in (6) use the indicator of the classes missing $[1,B]$. This gives the $O_\epsilon(B^{-\gamma+\epsilon})$ tail for all classes. The small-atom proof following (8) applies verbatim. Passing to the limit proves the first assertion and convergence of the power sums on any chosen subset by the Hölder estimate in §5 for $h<p<1$. For $p\ge1$ use the Lipschitz bound on $[0,1]$.

Fix a lower date $j$. For sufficiently large $k$, every bounded orbit from the finite support of $\pi_{\lfloor9j/10\rfloor}$ stays within $L_k$. Any two inputs on the support from one unbounded class merge before that exit, since there are just finitely many pairs and their finite connecting paths fit in all sufficiently large caps. Distinct classes cannot share an exit. Therefore the positive outcomes of the old source at cap $L_k$ carry exactly its unbounded class masses. The $\ell^1$ and power-sum comparisons in (3) and §5, now between $j$ and $k$, allow the source to be changed with error $O_A(j^{-A})$. Let $j$ tend to infinity. This proves the second assertion of (14).

Set $d=\sum_{i\in D}d_i$ and $V=\sum_{i\in D}d_i^2$. For $h<p<1$ Hölder interpolation yields
$$
 d\le\left(\sum_{i\in D}d_i^p\right)^{1/(2-p)}
       V^{(1-p)/(2-p)} .
$$
In particular for all sufficiently small $\epsilon>0$,
$$
 d\ll_\epsilon V^{\gamma/(1+\gamma)-\epsilon}. \tag{15}
$$
The signed cap discrepancy limit $(I_X-6U_X)/X^2$ in [that calculation](../atg/cap-growth.md#2-what-is-proved) is an explicit strictly positive constant times $V$. Thus (15) gives a power upper from this limit without optimizing a separate cutoff. A uniform proof that the discrepancy has nonpositive liminf would settle boundedness. The small-atom result improves the quantitative implication, leaving the required sign open.

## 8. A smaller source and an optional stronger hypothesis

[Compact source handoff](handoffs/compact-exit-source.json)

All assertions for the source law through (14) still hold with $v=\lfloor k^\alpha\rfloor$ at any fixed $0<\alpha<1$. In (2), (3) and (6) use a larger inverse power of $v$, since $v$ now grows more slowly than $k$. Every upper-cap cost decreases and the uniform dependence on $B$ in (8) is unchanged. This gives a list on $2^{k^\alpha+O(1)}$ sources. The cap graph for their eventual exits can still be large.

Here is a separate quantitative refinement conditional on [the unrefereed uniform landing statement](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-960dbcb247). Only the following part of its claim is needed. For starts uniform in $[Z,2Z)$, $2\le B\le Z$, with $\beta=0.0661$, all but $O(B^{-\beta})$ reach $[1,B]$ within $O(\log Z)$ shortcuts. Indeed in the stated time bound choose $b=\log_2 B$, including the discarded mass and nonarrivals. The source report flags the onset as ineffective. The refinement here is a conditional deduction. No such time bound is used in §§1–7.

Take $Y=2^{\lfloor k^\alpha\rfloor}$ and $B\le Y/2$. Apply that hypothesis to $Z=Y/2$ and $Y$. The law $\pi_v$ has point weights $O(1/Y)$. Through any fixed $C\log Y$ steps from this support, $T^i x+1\le(3/2)^i(2Y+1)<L$ for all sufficiently large $k$. Consequently (8) improves to $O(B^{-\beta})$. For $Y/2<B\le 2Y$ use the result at $Y/2$. This argument needs the changed source. A time bound with an unspecified large constant alone would allow an earlier cap exit when $Y=X^{9/10}$.

Balancing $tB^h$ with $B^{-\beta}$ now gives exponent $\beta/(h+\beta)=0.0650554\ldots$ in the second bound of (1). Round $t^{-1/(h+\beta)}$ up to a dyadic, truncated at $2Y$ where all outcomes are covered. The summable charge estimate then holds for $p>h/(h+\beta)=0.9349445\ldots$ below one. The same improvement for true classes follows directly from the nonarrival bound. Formula (15) holds with $\beta/(h+2\beta)-\epsilon$ in the exponent, by the same interpolation. All these claims leave the largest single exit uncontrolled.
