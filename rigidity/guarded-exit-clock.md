# The best exit date at each integer, with a minimum restriction

**Paper bound for boundedness.** At every possible exit integer choose any one date, even the best date for that integer after seeing the data. The joint mass at these selected dates saves both a square root in the clock scale and a power in the height of the minimum before exit. Fractional moments permit a further truncation to large exit values in probability. One persistent exit with high mass is still the unresolved case.

[Clock comparison](../inverse/exit-clock.md) · [Minimum estimate](../inverse/minimum-tail.md) · [Positive source law](exit-atoms.md) · [Fixed snapshot](guarded-snapshot.md) · [Checks](checks/guarded_exit_clock.py) · [Data](evidence/guarded_exit_clock.json) · [Handoff](handoffs/guarded-exit-clock.json)

## 1. Statement

Use the shortcut $T$, $X=2^k$, $N=X/32$, $L\ge3X$, first exit $\tau$ and value $F$ of [the formal block test](../research/exit-block.md). Choose a uniform Hankel cell $x=n+j$. Let $m(x)=\min_{0\le i\le\tau(x)}T^i x$ on paths that exit. Define for integers $B\ge1$
$$
 a_{k,B}(y)=\sqrt k\max_{d>k}
       \Pr\{\tau(x)=d,\ F(x)=y,\ m(x)\ge B\},\qquad y>L.
$$
Write $a_k=a_{k,1}$. Uniformly over caps, for all $\epsilon>0$,
$$
 \boxed{\qquad
 \sum_{y>L}a_{k,B}(y)\ll_\epsilon
 \begin{cases}
 B^{-\gamma+\epsilon},&B\le X^{1/4},\\
 B^{-0.042+\epsilon},&B>X^{1/4},
 \end{cases}
 \qquad \gamma=1-H_2(\log_3 2). \qquad} \tag{1}
$$
A second estimate treats all paths regardless of minimum:
$$
 \boxed{\qquad
 \sum_{y>L}a_k(y)^p\ll_p1
       \qquad\text{for every } p>0.959 .
 \qquad} \tag{2}
$$
In particular the sum of $a_k(y)$ over values with $a_k(y)\le t$ is $O_p(t^{1-p})$ for $0.959<p<1$. Thus if the **largest** normalized probability tends to zero, every possible choice of one date per value has vanishing total normalized probability too. An actual proof of this decay would settle `noDivergentOrbit` by [the lower comparison on five dates](../inverse/exit-clock.md). The test includes first exits long after any clock proportional to $k$.

## 2. Two comparisons of sets of outcomes

Write $\mu_k=(F_L)_*\pi_{\lfloor9k/10\rfloor}$ for [the compact rational law](exit-atoms.md#2-rational-sources-and-a-positive-comparison-of-arbitrary-exit-sets), including the outcome zero for nonexit. For every subset $E$ above the cap, even one chosen using $a_k$, and all $A>0$ we have
$$
 \sum_{y\in E}a_k(y)\le C\mu_k(E)+O_A(k^{-A}). \tag{3}
$$
For $B\le k^D$ with any fixed $D$ the version needed for (1) is
$$
 \sum_{y>L}a_{k,B}(y)
 \ll_\epsilon B^{-\gamma+\epsilon}+O_{D,A}(k^{-A}). \tag{4}
$$

Here are details. Set $u=\lfloor k/2\rfloor$, $Y=2^u$. In [the retained-date comparison, §§1 and 2](../inverse/exit-clock.md#1-a-comparison-with-the-remaining-date-kept) keep the outcome pair $(F,\tau)$ at exit, with a single cemetery state for no exit. For (4), send a path to the same cemetery state if it falls below $B$ before exiting. For (3) use no lower cutoff. All shifts of the remaining time leave the cemetery state fixed.

Shorten the prefix to $r=\lceil C_A\log_2 k\rceil$ as in [the clock upper proof](../inverse/exit-clock.md#2-shortening-the-prefix-and-proving-the-upper), discarding the retained-word restriction on the initial cap only for an upper estimate. Specifically, for a late path the residual pair at date $r$ is the original pair with the date reduced by $r$. Ignoring the earlier states can add paths to the upper. Of the original prefix words keep those with $s\le0.55r$ odd departures. The discarded binomial tail and all errors can be made $O_A(k^{-A-2})$ by taking $C_A$ and the auxiliary exponents large enough. Each retained word produces a progression of stride $3^s$ at log scale $v=k+O(1)-r+s\log_2 3$, with $2^v/L$ smaller than any specified inverse power after the same choice. The [one-point clock argument](../atg/tao-clock.md) allows any fixed multiple of $\log k$ trits here.

The coupled progressions meet at the same time, so the entire law of the pair is compared in $\ell^1$. The local comparisons from the prefix to the stopped level use times at most half the available binary digits, at levels at least $u-O(1)$. Since $Tz\ge z/2$, all those paths stay above $2^{u/2-O(1)}$, hence above $B$ when $B\le k^D$ and $k$ is sufficiently large. The lower cutoff therefore adds no local error in (4). The upper cap error accumulated while descending from $v$ is $O(\sqrt{2^v/L})$ by the slope moment, and the expected number of substitutions is $O(k)$. This proves the stated error order also after multiplying by $\sqrt k$.

Stop the scale walk on first reaching a level at most $u$. Its endpoint lies in $(u-1,u]$, so its octave is inside $[Y/2,2Y)$ with point probabilities $O(1/Y)$. The maximum probability of any one stopping date is $O(1/\sqrt k)$ by the binomial mode bound. A fixed terminal integer $z$ with a noncemetery result has one pair $(F(z),\tau(z))$. For a prescribed total date at its value, at most **one** walk date can satisfy the equation $r+\text{walk date}+\tau(z)=d_{F(z)}$. Consequently the upper left side of (3) is bounded by
$$
 \frac{C}{Y}\#\{Y/2\le z<2Y:F(z)\in E\}
       +O_A(k^{-A}). \tag{5}
$$
In (4) the corresponding count is of those $z$ exiting before any visit below $B$. All constants are uniform in the choice of the dates.

For (3), use [the positive-integral bound (3)](cap-flux.md#1-a-positive-integral-of-octave-means) on the two octaves of (5). By [the comparison of rational sources](exit-atoms.md#2-rational-sources-and-a-positive-comparison-of-arbitrary-exit-sets), each resulting integral at levels $u-1,u,u+1$ is bounded by a constant times $\mu_k(E)$ plus $O_A(k^{-A})$. The label $g(z)=\mathbf1_{F(z)\in E}$ is invariant on all internal edges. This proves (3).

For (4) take $g(z)$ to be the indicator of exiting before dropping below $B$. This indicator agrees across the edge from every $B\le z\le L$, including agreement with the specified boundary values. Let $0<\delta<\min(\epsilon/6,\gamma/6)$ and $w=\min(u-2,\lceil B^\delta\rceil)$. For large $B$ with $B\le k^D$, we have $w\gg_D B^{\min(\delta,1/D)}$ and $2^{w/2-O(1)}>B$. The comparisons of the positive integrals at levels $u-1,u,u+1$ and $w$ use invariance only at states at least $2^{w/2-O(1)}$. Indeed before the last move of the descending-ladder argument every scale is at least its starting level. The coupled local progressions use at most half the available digits, as above. Thus the absolute comparison in (5) costs
$$
 O_{A'}(w^{-A'}+\sqrt{2^{u+1}/L})
$$
in addition to $O_A(k^{-A})$. Take $A'$ large in terms of $D,\epsilon$. The second summand is exponentially small in $k$. The first is $O(B^{-\gamma})$.

The remaining integral at $w$ is at most a constant times the mass in $[2^{w-1},2^{w+1})$ on trajectories that leave before dropping below $B$, with each starting weight bounded by $C2^{-w}$. Apply [the first-failed-stage bound (9)](exit-atoms.md#3-replacing-the-source-by-actual-low-exits) with the largest dyadic strictly below $B$ and a deadline $O_\delta(w)$. The integral is
$$
 \ll_\delta w^2(B^{-\gamma+\delta}+2^w/L)
 \ll_\epsilon B^{-\gamma+\epsilon}+O_A(k^{-A}).
$$
The case of bounded $B$ follows from (3) with all exits allowed. This proves (4).

## 3. Large cutoffs and fractional powers

To conclude (1), choose $D>4/\epsilon$ and use (4) for $B\le k^D$, taking $A$ large enough. For $k^D<B\le X^{1/4}$, discard the date restriction and use [the minimum estimate](../inverse/minimum-tail.md) with loss $\epsilon/2$ in its exponent. The factor $\sqrt k\le B^{1/(2D)}$ is absorbed. For $B>X^{1/4}$ use the [two-window estimate (2)](../inverse/overlap-tail.md) and absorb $\sqrt{k}$ into $B^\epsilon$. When rounding a threshold near $X^{1/4}$ down to a dyadic below that switch, use the preceding minimum estimate. If $B>X$, use $X$ there in place of $B$, since $B\le3X$ unless the event is empty. This gives (1).

For (2) let $\lambda_k(y)$ be the probability of exiting at $y$ at any date strictly after $k$. Define $r_k(y)=(a_k(y)-C\mu_k(y))_+$ with the constant of (3). Applying (3) to the positive set gives
$$
 \sum_y r_k(y)\ll_A k^{-A}.
$$
For $0.959<q<1$ the first bound of [the two-window estimate](../inverse/overlap-tail.md) gives $\sum_y \lambda_k(y)^q\ll_q1$ by summing dyadic mass bands. Hence
$$
 \sum_y r_k(y)^q\le k^{q/2}\sum_y\lambda_k(y)^q\ll_q k^{q/2}.
$$
For $q<p<1$ interpolate by Hölder with exponents on the two sums $\theta=(p-q)/(1-q)$ and $1-\theta$. Taking a sufficiently large inverse power in (3) gives $\sum_y r_k(y)^p\ll_{p,A}k^{-A}$ for any prescribed $A$. The source satisfies $\sum_{y>L}\mu_k(y)^p\ll_p1$ for all $p>1-\gamma$ by [the compact-source estimate (1)](exit-atoms.md#1-the-upper-bounds). Subadditivity gives (2) below one. The case $p\ge1$ follows from the original sum bound.

**Consequence for search.** Fix $0.959<p<1$, $B\ge2$ and $0<t<1$. Among the selected best dates, the total normalized mass outside those with $a_k(y)>t$ and a prior visit to $[1,B)$ is
$$
 O_{\epsilon,p}\big(t^{1-p}+ B^{-0.042+\epsilon}\big).
$$
Each of the remaining values is determined by at least one actual low source. For a given $y$, the earlier part of each trajectory still has to arrive at the correct clock to use that source. Ignoring this restriction would discard the factor $\sqrt{k}$. Neither estimate rules out a large single contribution from one genuine small orbit. The proof uses exact integer dynamics before transferring to the [formal exit block](../research/exit-block.md) or the single-date alternative. A marked exit at 5 has exactly the same algebra away from that input and illustrates the need for a low-orbit argument.

## 4. Exact replay

Run `python rigidity/checks/guarded_exit_clock.py --check`. The script reconstructs the [one-date tables](../inverse/exit_clock.json), then splits each integer/date count according to its minimum. It independently verifies the exit value and remaining time from the **first** visit below the chosen cutoff. There are 24 cases including marked terminals at 3 and 5.

At $k=16$, $XN=134{,}217{,}728$, the table gives integer cell counts before multiplying by $\sqrt k/(XN)$. The first two columns choose the best date at each exit using the indicated cutoff. At $B=X/4$, the third numerical column allows a new maximizing date after filtering and the last two use the original best dates. The last two columns sum to the first numerical column. The high part at the old dates can be strictly smaller than the reoptimized high part.

| Map and cap | Best sum | Best at 16 | Best at $X/4$ | High at old dates | Low at old dates |
|---|---:|---:|---:|---:|---:|
| $+1,\ 3X$ | 840698 | 840698 | 436742 | 390138 | 450560 |
| $+1,\ 64X$ | 433656 | 433656 | 425464 | 423416 | 10240 |
| $+1,\ 3X$, mark 5 | 2868218 | 840698 | 436742 | 390138 | 2478080 |
| $+1,\ 3X$, mark 3 | 840698 | 840698 | 436742 | 390138 | 450560 |
| $-1,\ 3X$ | 817503 | 817503 | 416247 | 377335 | 440168 |
| $+5,\ 3X$ | 829675 | 829675 | 423215 | 380207 | 449468 |

A marked terminal is an artificial exit on first reaching the specified input. It violates the original orbit rule at that site. These computations test the finite decomposition and the choice of dates. They give no numerical certificate for the asymptotic constants.
