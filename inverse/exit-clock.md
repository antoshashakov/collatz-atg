# A square-root upper at exact exit dates

**Boundedness only. Paper proof.** Let $T(2x)=x$, $T(2x+1)=3x+2$, $k\ge5$, $X=2^k$, $N=X/32$, $L\ge3X$. For positive $x$ let $\tau(x)$ denote first exit above $L$, taking infinity if absent, and let $F(x)=T^{\tau(x)}x$ on finite exit and zero otherwise. Put
$$
 A(y,d)=\frac{\#\{(n,j):\tau(n+j)=d,\ F(n+j)=y\}}{XN},
 \qquad X\le n<2X,\quad 0\le j<N,\quad d>k,\quad y>L.
$$
All dates in $A$ are finite integers. The counts are computable by following the cap graph until exit or repeat. The following bounds hold uniformly in $L$.

**Upper.** For any individual choice of date at each exit value,
$$
 \boxed{\qquad \sum_{y>L}\max_{d>k} A(y,d)\ll k^{-1/2}.\qquad}
 \tag{1}
$$
More generally the bound is $O(w/\sqrt k)$ for the total of the largest $w$ dates at each exit, even if $w$ is allowed to vary with $k$.

**Sharpness at one low input.** Put $\gamma=\log_2 3$, $\nu=1-\gamma/2$. For every fixed positive odd $m$ prime to 3 there is $c_m>0$ such that whenever $k$ is sufficiently large and $\tau(m)<\infty$,
$$
 \boxed{\quad
 \sum_{\ell=0}^4 A\big(F(m),\tau(m)+\lfloor k/\nu\rfloor+\ell\big)
 \ge c_m/\sqrt k.
 \quad}
 \tag{2}
$$
The shift of five consecutive dates is independent of the unknown density constant and the entire upper excursion. Here the first comparison date is fixed **by $m$**. The constants are not intended as practical cutoffs.

Thus it would suffice to improve
$$
 \max_{y>L,\ d>k} A(y,d)=O(k^{-1/2})
 \quad\text{to}\quad o(k^{-1/2})
 \tag{3}
$$
along a single unbounded sequence of $k$ and caps $L\ge3X$. A positive unbounded orbit reaches a fixed odd unit $m$ with the same property, contradicting (2). Conversely if every orbit is bounded then any finite source set admits a common cap, making all those entries zero. With a prescribed cap such as $3X$ only the forward implication is needed. One may further restrict (3) to the five specified dates and one specified endpoint for each fixed $m$ separately, with zero cost when $\tau(m)=\infty$. The rate improvement remains open.

The [Lean comparison](../lean/ATG/ExitMass.lean) uses blocks of $27k+1$ consecutive dates with a vanishing mass hypothesis. The paper result here replaces that length by a constant and gives a quantitative upper on the corresponding probabilities. It uses a stopped random walk with the **date retained throughout**, the positive predecessor argument and a smoothed initial interval in the lower bound. A total-mass comparison that discards the date would lose the factor in (1).

[Exit probabilities](overlap-tail.md) · [Exact tests](exit_clock.py) · [Data](exit_clock.json) · [Handoff](handoffs/exit-clock.json)

## 1. A comparison with the remaining date kept

For $1<\beta\le2$, let $D(v)$ denote the distribution of $(F(x),\tau(x))$ on uniform integers in $[2^v,\beta2^v)$. Use one cemetery outcome for $\tau=\infty$. Define $\mathcal S$ on distributions by adding 1 to every finite clock, preserving the exit value and the cemetery outcome. For fixed $\beta$, all $A>0$ and large $v$,
$$
 D(v)=\mathcal S\frac{D(v-1)+D(v+\gamma-1)}{2}+E(v),
 \qquad
 \|E(v)\|_1\ll_{A,\beta} v^{-A}+\min(1,2^v/L).
 \tag{4}
$$
In particular the error is controlled **after summing over all dates**.

This is the [local comparison](../rigidity/local-transport.md#2-a-uniform-local-mean-identity) with one change. For a progression $3^s j+c$ with $j$ in an interval of length $B$ and $s\le C\log_2\log_2 B$, that proof compares its endpoint average to the full interval by matching terminal integers at the **same** clock. The input is the [short clock estimate from Tao (7.10)](../atg/tao-clock.md). On each match that stays below the cap until the comparison, both remaining pairs $(F,\tau)$ are identical. This gives the same coupling bound for distributions, since a mismatch of probability $p$ costs at most $2p$ in $\ell^1$. When splitting an interval at its first parity the remaining dates must be increased by 1, giving $\mathcal S$. The cap term bounds the exceptional paths using the slope martingale. For $2^v/L$ bounded below use boundedness of both distributions.

Let $V_0=v$ and take independent increments $-1,\gamma-1$ with equal probabilities. Stop at the first $\sigma$ with $V_\sigma\le u$ where $u<v$. For $u$ large the exact telescoping formula is
$$
 D(v)=\mathbb E\mathcal S^\sigma D(V_\sigma)
       +\sum_{i\ge0}\mathbb E\big[\mathbf1_{i<\sigma}\mathcal S^i E(V_i)\big].
 \tag{5}
$$
Indeed $V_i=v-i+\gamma J_i$ with $J_i$ a binomial count, and $\mathbb E\sigma\le(v-u+1)/\nu$ by stopping the drift with overshoot at most 1. One can truncate first and pass to the limit. The cap cost summed in expectation is at most $C\sqrt{2^v/L}$, since $\mathbb E2^{(V_i-v)/2}=\rho^i$ with $\rho=(1+\sqrt3)/(2\sqrt2)<1$. With $u$ comparable to $v$ the other errors sum to $O_A(v^{1-A})$.

## 2. Shortening the prefix and proving the upper

Take $r=\lceil C\log_2 k\rceil$ with $C$ sufficiently large. For an initial log scale $s=k+O(1)$ and a parity word of length $r$ with $j\le0.55r$ odd steps, the endpoint law of $(F(T^r x),\tau(T^r x))$ conditional on the word is
$$
 D(v)+O_{\ell^1}(k^{-3}),\qquad v=s-r+\gamma j.
 \tag{6}
$$
Indeed the word selects one residue modulo $2^r$ and produces a progression of stride $3^j$ over an interval of length $(\beta-1)2^{s-r}$ up to bounded endpoint changes. Its intercept lies in $[0,2\cdot3^j)$ by the shortcut affine formula. Apply the progression comparison in §1 with $j=O(\log k)$, choosing $C$ so large that $2^v/L\ll k^{-10}$. The bound holds uniformly for fixed bounded variations in $s-k$. The original probabilities of the words are $2^{-r}+O_\beta(2^{-k})$. The excluded odd counts have total probability $O(k^{-3})$ by the binomial tail bound after increasing $C$.

For (1), bound the original multiplicity by $N$, and work on each of the two octaves at $s=k,k+1$ with $\beta=2$. Any contributing late start has clock $d-r$ after the prefix. We may overcount by dropping the requirement of no earlier exit. For each retained word use (6) and (5) with $u=k/2$. The summed errors are $O(k^{-3})$. The stopping time has
$$
 \sup_i\Pr(\sigma=i)\ll k^{-1/2}.
$$
Indeed $\sigma=i$ implies $i\ge v-u\gg k$ and $V_i\in(u-1,u]$, determining at most one $J_i$ since $\gamma>1$. The binomial mode has mass $O(i^{-1/2})$.

Every terminal interval in (5) is contained in $[2^{u-1},2^{u+1})$ and gives each integer mass $O(2^{-u})$. For each such integer $z$ with finite remaining date, at most $w$ choices of $\sigma$ can place $r+\sigma+\tau(z)$ in a prescribed set of $w$ dates at exit $F(z)$. Thus each $z$ costs $O(w 2^{-u}/\sqrt k)$. Sum in $z$, average over words, and take the optimizing date sets. This proves (1).

## 3. Comparing individual probabilities to a fixed low interval

For the lower bound set $\beta=2^{1/64}$ and integrate the source means with $s=k+\omega$ over
$$
 \Omega=[3/64,15/16].
$$
The whole range of source intervals is in the Hankel interior where each input has multiplicity $N$ for large $X$. Indeed $2^{3/64}>1+1/32$ and $15/16+1/64<1$. A fixed event averaged in this way is bounded above by a constant times its Hankel probability, since every interval has length $\gg X$.

Keep words in (6) whose first four steps are even and whose slopes $3^{j_i}/2^i$ never exceed 1, where $j_i$ is the odd count through $i$ steps. These words have positive total probability bounded away from zero. After four even steps the mean-one slope martingale has value $1/16$, so at most $1/16$ of those continuations ever exceed 1. The high odd counts already discarded have vanishing probability. On every retained word the first $r$ states stay below $L$ by $T^i x\le 2X+(3/2)^i$.

Fix a large integer $V$ independent of $k$. Use the walk from
$$
 v_0=k-r+\gamma j,\qquad u_0=V-1/2
$$
and stop at $u_0$. For the initial $D(v_0+\omega)$ equation (5) uses the same clock, translating both levels by $\omega$. At any **fixed exit value and fixed total date**, the integral over $\Omega$ of the absolute error in this comparison is
$$
 \ll_A k^{-3}+k^{-1/2}V^{1-A}
 \tag{7}
$$
for any fixed $A>1$. Here the $k^{-3}$ term includes (6). This is why the source mean is smoothed.

To prove (7), at walk levels at least $k/2$ use (4) with a sufficiently large exponent and the cap estimate following (5). Now group the other levels before stopping into unit intervals $[l,l+1)$ with $l\ge\lfloor u_0\rfloor$. At time $i$ there is at most one binomial count with level in that interval. Its probability is $O(k^{-1/2})$, since $i\gg k$ is needed to get there. Drop the condition of earlier survival in this bound on the absolute error. If the prescribed remaining date at the start of (5) is $d'$, the error comes from coordinate $(y,d'-i)$. For every possible level in $[l,l+1)$ its integral after translation is at most
$$
 \int_l^{l+2}|E(w)_{y,d'-i}|\,dw.
$$
Summing in $i$ now costs at most the integral of the $\ell^1$ norm in (4), since all finite coordinates are distinct. Negative dates contribute zero. Summing over $l$ and using $2^{k/2}/L\ll 2^{-k/2}$ proves (7). Without integration the error coordinates at different times could be evaluated at unrelated nearby levels.

## 4. Lower clock probabilities

At $i=k/\nu+O_V(\log k)$ let an integer $j'$ give an overshoot
$$
 J=u_0-v_0+i-\gamma j'\in[1/100,99/100].
$$
Then
$$
 \Pr(\sigma=i,\ J_i=j')\gg k^{-1/2}
 \tag{8}
$$
with an absolute constant for all sufficiently large $k$ depending on $V$. In this assertion the constant implicit in $O_V(\log k)$ can be arbitrarily large but fixed. Indeed $j'=i/2+O_V(\log k)$, so this binomial atom has the stated order by Stirling. Conditional on the count, a positive fraction of the paths first cross at this date. Here are details.

Read the increments backwards, and require the first $b$ to be $-1$, for a sufficiently large fixed $b$. Conditional on the count this has probability bounded below in terms of $b$. The remaining increments are sampled without replacement with odd fraction at most $0.55$ for large $k$. For small fixed $\theta>0$ put
$$
 q_\theta=0.45e^{-\theta}+0.55e^{(\gamma-1)\theta}<1 .
$$
The exponential moment of a sum of $l$ of these increments is at most $q_\theta^l$. To see this, expand the product of the $l$ factors $e^{-\theta}(1+(e^{\gamma\theta}-1)I)$, with $I$ the odd indicator. For a product of $s$ distinct indicators the expectation is at most $0.55^s$ by sequential sampling. The probability that any such prefix sum reaches $b-1$ is thus at most $e^{-\theta(b-1)}/(1-q_\theta)$, smaller than $1/2$ by choosing $b$. The reverse partial sums of the whole path are then at most $-1$ after every positive number of steps. As $J<1$, all earlier forward levels exceeded $u_0$. This proves (8).

## 5. Five dates suffice at any fixed unit

Use the [capped positive predecessor bound](prefix-cap.md) for $m$. For every sufficiently large fixed $V$, at least $c 2^V$ integers $z\in[2^{V-1},2^V)$ reach $m$ with every prior state at most $2^V$. Here $c>0$ depends only on $m$. Let $b_z$ be the first arrival time, at most $2^V$. For large $k$ the cap contains each arrival, so if $m$ exits we have
$$
 F(z)=F(m),\qquad \tau(z)=b_z+\tau(m).
$$

For each such $z$ put $\alpha=\log_2 z-u_0\in[-1/2,1/2)$. For any retained initial word, consider the five walk times
$$
 i_\ell=\lfloor k/\nu\rfloor+\ell-r-b_z,\qquad 0\le\ell\le4.
$$
At one of these times the overshoot $J=u_0-v_0+i_\ell-\gamma j'$ for a suitable integer $j'$ satisfies
$$
 J\in[1/100,99/100],\qquad \alpha+J\in[1/16,15/16].
 \tag{9}
$$
Indeed the required intersection for $J$ has length at least $0.4275$. The five translates $0,1,2,3,4$ modulo $\gamma$ have maximum circular gap $2-\gamma<0.416$, as seen by ordering them as $0,2-\gamma,4-2\gamma,1,3-\gamma$. For large $k$ the chosen $j'$ is between 0 and $i_\ell$, and (8) applies.

Whenever that stop occurs, the interval defining $D(u_0-J+\omega)$ contains $z$ for each
$$
 \alpha+J-1/64<\omega\le\alpha+J.
$$
This lies in $\Omega$ by (9). The probability assigned to $z$ in each such interval is at least a fixed multiple of $2^{-V}$. Consequently the sum of the five prescribed output probabilities in the main term of (5), integrated over $\Omega$, is at least $c'/\sqrt k$ with $c'>0$ independent of $V$. One simply adds the nonnegative contributions over all $z$, each with its selected date. Earlier prefix steps were internal, and the clock is exactly
$$
 r+i_\ell+b_z+\tau(m)=\tau(m)+\lfloor k/\nu\rfloor+\ell.
$$
Choose $V$ large enough that the second error in (7), summed over the five coordinates, is less than half the main lower bound. Then let $k$ be sufficiently large. Average over the retained words and apply the source multiplicity comparison of §3. This proves (2).

## 6. Exact diagnostics

Run `python -B inverse/exit_clock.py --check`. The [data](exit_clock.json) check the five-translate geometry with rational intervals for $\gamma$, count the fair walk at four drop levels using integer comparisons $3^j 2^k\le 2^t$, and tabulate all actual finite exit probabilities at 24 windows. For $k=16$, each displayed column has denominator $134{,}217{,}728$.

| Odd rule and cap | Late cells | Sum of date maxima by exit | Largest single exit and date |
|---|---:|---:|---:|
| $+1$, $3X$ | 4,457,138 | 840,698 | 36,864 |
| $+1$, $64X$ | 1,515,367 | 433,656 | 10,240 |
| $+1$, $3X$, terminal 5 | 78,541,161 | 2,868,218 | 2,027,520 |
| $+1$, $3X$, terminal 3 | 4,457,138 | 840,698 | 36,864 |
| $-1$, $3X$ | 4,195,913 | 817,503 | 40,960 |
| $+5$, $3X$ | 4,711,739 | 829,675 | 34,816 |

The genuine $m=1819$ first exits in 23 steps at $252233$ for $L=3X$. All five entries at dates 100 through 104 are zero at this small scale. The large-$k$ threshold in (2) depends on $m$, and a start that eventually stops exiting gives no lower requirement thereafter. In the planted test with $m=5$ the five dates give counts $0,946176,843776,0,987136$. An isolated single date with a prescribed phase can miss a substantial signal. Plants change an edge at a low integer and are outside the genuine claim. The two other maps test the bookkeeping.

## 7. Earlier work and limits

The $k^{-1/2}$ scale has specific precedents. [Synchronized paradoxical returns, C364](https://rstation.ai/problems/collatz/papers/265), in its section on arbitrary restrictions, uses an earlier transient-antichain bound C131(15) for the largest incoming cell, and points to C174 for odd-step clocks. Its first-hit concentration uses [Leen, Brownian motion in Collatz orbits, v2](https://doi.org/10.5281/zenodo.23269488). The pair test there requires an outgoing record. Here (1) allows arbitrary cap-dependent exit sites and date selections at once, and (2) tests five prescribed shortcut dates, conditional on one specified input exiting. The earlier incoming estimates are context. No claim of priority for the square-root scale is intended.

Mali’s local query “Collatz first entrance local limit law shortcut time concentration nonstationary clock Tao Syracuse CLT” located [Leen's preprint on minima and arrival times](https://doi.org/10.5281/zenodo.23268758). See also [uniform first landings and clocks](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-960dbcb247), [first passage in translated intervals](https://rstation.ai/problems/collatz/papers/191/v2) and [joint passage times](https://hexagonmath.org/pdf/2612.01860v1). These provide context for concentrated arrival times. No local limit claim from those manuscripts is used here. The proof above uses the cited estimates derived from [Tao's positive majorant](https://arxiv.org/pdf/1909.03562#page=35) and the [public positive-density construction](prefix-cap.md).
