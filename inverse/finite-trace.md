# Finite cap bounds and one-sided summability of the trace

**Paper result for boundedness.** Keep the standard geometric gap law, odd map $S$, weights $W_j$, rewards $R_j$, positive integer trace $\mu_j$ and $K_j=\|\mu_j\|_1$ of [the harmonic trace](harmonic-trace.md). Thus
$$
 w(x)=\frac{3x}{3x+1},\quad W_j(x)=\prod_{i<j}w(S^i x),\quad
 R_j(x)=(W_j(x)-W_{j+1}(x))\delta_{S^j x},\quad
 \mu_j=\sum_{x>0\ \mathrm{odd}}\frac{R_j(x)}x,\quad
 c=\tfrac12\ln(4/3).
$$

For $X=2^k,\ N=X/32,\ L\ge3X$, let $\Lambda_{k,L}$ be the [actual normalized count of late exits](../research/late.md) in the overlapping matrix, with first exit above $L$ at a finite shortcut time strictly larger than $k$. The finite bound is
$$
 \boxed{\quad
 \Lambda_{k,L}\le
 C\left(c-\frac1m\sum_{j\in J}K_j\right)+\frac{C'}m
 \qquad(\varnothing\ne J\subseteq\{0,\ldots,k\},\ m=|J|).
 \quad}\tag{1}
$$
The constants are positive, absolute and independent of the chosen depths. The expression in parentheses may be negative. One can choose the $m$ largest traces, or any interval of $m$ consecutive depths. For a block $[a,b)$ the expression becomes $(I_b-I_a)/(b-a)$ by [the signed identity (11)](harmonic-trace.md#5-a-one-period-formulation-and-an-exact-balance).

There is also a finite test without the $1/m$ loss in (1). Its error decreases faster than any power of a depth parameter, uniformly in a separate forward clock (§5). Its missing estimate is a lower bound for the amount of weight absorbed after reaching a sparse set of origins.

The main structural result is a pointwise increasing sequence of nonnegative measures $\widetilde\mu_j$ of mass at most $c$ such that
$$
 \boxed{\qquad
 \sum_{j\ge0}\|\mu_j-\widetilde\mu_j\|_1<\infty .
 \qquad}\tag{2}
$$
In particular with $\mu=\lim_j\mu_j$ and $K=\|\mu\|_1$,
$$
 \sum_j\sum_y(\mu_j(y)-\mu(y))_+<\infty,\qquad
 \sum_j(K_j-K)_+<\infty,\qquad
 \sum_j(K_j-c)_+<\infty.
$$
The positive part is essential in this argument. Equation (2) controls one-sided deviations from the limiting trace itself, whereas absolute summability of **increments** alone is compatible with arbitrarily slow approach from above. The depth 13 [sign failure](harmonic-trace.md#6-tests-and-a-failed-stronger-inequality) still applies.

## 1. Stop at the first failed parity test

Let $T$ be the shortcut and $\alpha=49/50$. Mark the following positive odd integers
$$
 {\cal A}=\{1\}\cup
 \{x\ge3\ \mathrm{odd}: T^{\lfloor\log_2 x\rfloor}x>x^\alpha\}.
$$
For odd $x$ let $D(x)$ count the odd departures until the first mark $a(x)=S^{D(x)}x$, including the possibility $D(x)=0$. An even source starts at its odd part. There are two useful facts.

* **Sparse marks.** For dyadic $Y=2^h$, $|{\cal A}\cap[Y,2Y)|\ll Y^{1-\delta}$ for some $\delta>0$. Indeed, with at most $3h/5$ odd departures,
$T^h x\le 2\cdot3^{3h/5}+(3/2)^h<x^\alpha$
for sufficiently large $h$. Uniform parity words give $\delta=1-H_2(3/5)>0$ by the binomial bound with binary entropy $H_2$. In particular $\sum_{a\in{\cal A}}1/a<\infty$.
* **Short approach.** Every source reaches a mark in $D(x)\ll\log(2x)$ odd departures. At an unmarked odd $z$, run the test block and strip final twos to get an odd integer at most $z^\alpha$. The number of odd departures is at most $\log_2 z$. Iterate and sum a geometric series, stopping at the first mark even within a block. The shortcut path to that mark stays below $(x+1)^\gamma$ for $\gamma=\log_2 3$, since $T^i z+1\le(3/2)^i(z+1)$ and block starts decrease.

We also need a quantitative bound for visits to the marks on short random prefixes. For $U=2^v$, fixed $0<d<D_0$ and $x$ sampled from the integers in $[dU,D_0U)$, the probability of any visit to $\mathcal A$ by shortcut time $v/2$ is $O(U^{-\eta})$ for some $\eta>0$. The estimate applies to any fixed progression of positive relative size by comparison with the whole interval.

To prove it, take $0<\epsilon<\delta/4$. Except for $O(vU^{-\epsilon})$ of the inputs, every subword of the first $\lfloor v/2\rfloor$ parities has multiplier at most $U^\epsilon$. This follows from the mean-one slope martingale from each possible initial time, a union bound, and exact parity lifting. Each parity residue occurs at most twice its uniform count for large $U$. For retained paths, every state $z$ in that prefix lies between $d\sqrt U$ and $O(U^{1+\epsilon})$. Each earlier state is at least $z/(2U^\epsilon)$ by applying the same multiplier bound to the subword leading to $z$, with additive term at most $(3/2)^{v/2}=o(\sqrt U)$.

At time $t$ with $s$ odd departures landing on $z$ this implies
$$
 x\le2^t z/3^s
 \le x\exp(O(vU^\epsilon/z))
$$
by multiplying the exact factors $1+1/(3T^i x)$ at odd states. Thus for fixed $t,s,z$ there are $O(1+v U^{1+\epsilon}/z)$ possible starts. Sum over the marks from $d\sqrt U$ through $O(U^{1+\epsilon})$, over the $O(v^2)$ choices of $t,s$, and divide by $U$. The result is $O(v^3 U^{\epsilon-\delta/2})$, which proves the asserted power bound after including the discarded paths.

## 2. A measure with fast convergence in the stopping time

Keep two separate copies of the positive odd integers. The first records losses before the first mark. The second records all surviving weight at that mark. Set
$$
 B_j(x)=
 \begin{cases}
 (R_j(x),0),&j<D(x),\\
 (0,W_j(x)\delta_{a(x)}),&j=D(x),\\
 0,&j>D(x).
 \end{cases}
 \qquad
 \nu_j=(\ell_j,m_j)=\sum_{x>0\ \mathrm{odd}}\frac{B_j(x)}x .
$$
For even $x$ use its odd part as before. Thus $\sum_j\|B_j(x)\|_1=1$. For each fixed $j$ the loss part is dominated by $\mu_j$, and the mark component at $a$ by $\rho_j(a)/a$ using [the positive inverse identity (5)](harmonic-trace.md#1-local-rewards-use-the-same-positive-integer-at-both-places). This makes $\nu_j$ finite, including after a fixed logarithmic weighting of either site.

**Claim.** There is a limit $\nu=(\ell,m_*)$ of total mass $c$. For every $p,q\ge0$,
$$
 \sum_{j\ge0}(1+j)^p\|\nu_j-\nu\|_{(q)}<\infty,\qquad
 \|\nu\|_{(q)}<\infty ,
 \tag{3}
$$
where $\|\cdot\|_{(q)}$ sums absolute masses over both copies with weight $(1+\ln y)^q$ at site $y$.

To see this, introduce $P_j(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}B_j(x)$ with $P_{-1}=0$, and set $b=\gamma-1$. For every fixed $A>0$ and sufficiently large $v$,
$$
 E_j(v)=P_j(v)-\tfrac12P_j(v-1)-\tfrac12P_{j-1}(v+b),
 \qquad \sum_j\|E_j(v)\|_1\ll_A v^{-A} .
 \tag{4}
$$
Here is the added check relative to [the original recurrence (7)](harmonic-trace.md#2-a-summable-error-over-all-times-and-sites). Split sources into evens and odds. Even sources give the first translate exactly. Discard the initially marked odd sources at a cost bounded by twice their fraction in the total norm over time and both copies. On each other odd source, suppress the initial loss and replace the multiplier $w(x)$ on all future terms by 1, at combined cost $O(2^{-v})$. The successor progression $3z+2$ is matched to the full interval by [the joint clock argument](../rigidity/local-transport.md#2-a-uniform-local-mean-identity), using the [bound derived from Tao (7.10)](../atg/tao-clock.md). Except on mass $O_A(v^{-A})$, the two paths meet after the same number of odd departures, in at most $v/2$ shortcut steps. By §1 almost all these prefixes avoid the marks on both arms, with exponentially small error in $v$. All visited states on them are $\gg2^{v/2}$ so the losses and the deviation of the incoming weights from 1 cost $O(v2^{-v/2})$ in total. At the meeting integer, remaining measures agree after the same time shift. Endpoint rounding costs $O(2^{-v})$. This proves (4).

All nonzero terms in (4) have $j\ll 1+v$ and $\ln y\ll 1+v$ on the support, by the short approach. Consequently (4) holds with any extra weights $(1+j)^p(1+\ln y)^q$, by increasing $A$ on the unweighted estimate.

Write $Q_j(V)=\int_V^\infty P_j(v)\,dv$. Integrating over all real $v$ gives $Q_j(-\infty)=2\nu_j/\ln2$ since each odd source occurs with all its doubles. For large fixed $V$,
$$
 Q_j(V)-Q_{j-1}(V)=
 \int_{V-1}^{V}P_j(v)\,dv-
 \int_V^{V+b}P_{j-1}(v)\,dv+
 2\int_V^\infty E_j(v)\,dv.
 \tag{5}
$$
This is the integrated form of (4). The two boundary sums vanish at all sufficiently large $j$ for this fixed $V$, as does $Q_j(-\infty)-Q_j(V)$. Integrating the weighted form of (4) now gives absolute summability of $(1+j)^{p+1}\|\nu_j-\nu_{j-1}\|_{(q)}$ for every fixed $p,q$. Summing the tails proves (3).

Take total signed mass in (5), then sum over all $j\ge0$. The left side telescopes to $2\|\nu\|_1/\ln2$ and the boundary terms give $1-b+O(2^{-V})$ since the total recorded mass from each integer is 1. The final integral tends to zero as $V\to\infty$. Thus $\|\nu\|_1=(1-b)\ln2/2=c$.

## 3. Restoring the original trajectories

The first mark divides the time line at an actual odd state. Resuming there gives an exact identity, including trajectories that cycle or never descend again,
$$
 \mu_j=\ell_j+\sum_{t=0}^j\sum_a m_t(a) R_{j-t}(a).
$$
Replace $\ell_j,m_t$ by $\ell,m_*$ and reverse the time index in the resulting sum. This defines
$$
 \widetilde\mu_j=\ell+\sum_a m_*(a)\sum_{r=0}^j R_r(a).
$$
It increases coordinatewise with $j$ and obeys
$$
 c-\|\widetilde\mu_j\|_1
  =\sum_a m_*(a) W_{j+1}(a).
 \tag{6}
$$
Each mark has $\sum_r\|R_r(a)\|_1\le1$ by telescoping. Hence
$$
 \sum_j\|\mu_j-\widetilde\mu_j\|_1
 \le\sum_j\|\ell_j-\ell\|_1+
      \sum_t\|m_t-m_*\|_1 <\infty .
$$
This proves (2). The stronger, time-weighted form of (3) need not follow for the restored trajectories by this argument. A single mark could make a loss at a much later date. In particular the proof supplies no estimate on how fast the right side of (6) tends to zero, or even that it tends to zero.

One consequence is an exact shape constraint on the signed discrepancy. Let $C_n=\sum_{j<n}\sum_a m_*(a)W_{j+1}(a)$. Then $C_n$ is nonnegative, increasing and concave on the integers. Also $I_n-C_n$ tends to a finite constant with absolutely summable increments. This gives $I_n\ge-O(1)$ uniformly. The direction needed to rule out divergence is $I_n\le o(n)$ along a subsequence.

## 4. Returning to the actual finite cap

For any $g:\mathcal A\to[0,1]$ set
$$
 F_g(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}
  W_{D(x)}(x)g(a(x)).
$$
Test (5) against $g$ in the second copy, sum over $j$ and use (4) with one extra power. Uniformly in $g$,
$$
 \int_{v-1}^v F_g(w)\,dw-\int_v^{v+b} F_g(w)\,dw
 =\frac2{\ln2}\langle g,m_*\rangle +O_A(v^{-A}).
 \tag{7}
$$

The minus sign in this formula can be removed with no growing loss. Let $Z_i$ be a random walk from zero with increments $-1,b$ of equal probability, let $\sigma=\inf\{i\ge1:Z_i<0\}$ and let $H=-Z_\sigma$. Then $0<H\le1$ and $\Pr(\sigma>i)\le((1+\sqrt3)/(2\sqrt2))^i$. For a bounded $F$ and its primitive $B$, the left side of (7) with $F$ in place of $F_g$ is twice $B(v)-\mathbb E B(v+Z_1)$. Sum this equality in expectation along steps $i<\sigma$. All positions before the stop have $v+Z_i\ge v$ and $\mathbb E\sigma<\infty$. Increments of the primitive are uniformly bounded, which justifies the telescoping even for an unbounded primitive. It gives
$$
 \boxed{\quad
 \mathbb E\int_{v-H}^v F_g(w)\,dw
 =\frac{\mathbb E\sigma}{\ln2}\langle g,m_*\rangle+O_A(v^{-A}).
 \quad}\tag{8}
$$

Now take the actual indicator $g_L(x)$ of a finite exit above $L$, and $v=k/4$. The [delayed cap estimate (4) and comparison (2)](../rigidity/cap-flux.md) give
$$
 \Lambda_{k,L}\le C_1\mathbb E\int_{v-H}^v D_{g_L}(w)\,dw
                        +O_A(k^{-A}),
$$
where $D_{g_L}$ denotes the integer octave mean. Indeed every late start still has exit bit one after the quarter-length delay, every such integer has multiplicity at most $N$, and the two covering octaves have exponents $k,k+1$. The delay and cap checks for the upper octave are in [the minimum estimate, §3](minimum-tail.md#3-removing-all-dependence-on-the-height-of-the-initial-window).

For $x<2^{v+1}$ the full path to its first mark lies inside the cap by §1. An exiting path is simple until exit, since an earlier repeat inside the cap would force it to stay there forever. By the [reciprocal packing bound](trace-rank.md#2-reciprocal-summability-for-an-individual-path), $W_{D(x)}(x)\ge c_0>0$ uniformly on these exiting paths. Indeed $-\ln w(y)\le1/(3y)$ and the reciprocals on a simple segment have bounded sum. Thus $D_{g_L}(w)\le F_{g_L}(w)/c_0+O(2^{-v})$ throughout the ladder integral, using interval lengths in place of integer denominators on the right. From (8),
$$
 \Lambda_{k,L}\le C_2\sum_a m_*(a)g_L(a)+O_A(k^{-A}).
 \tag{9}
$$

For $j\le k$ and $a\le 2^{k/4}$ the first $j+1$ odd steps and intervening shortcut states are below the cap for all sufficiently large $k$, since
$(2^{k/4}+1)(3/2)^{k+1}=o(2^k)$.
The same simple-segment bound gives $g_L(a)\le W_{j+1}(a)/c_0$. The remaining $a$ have total $m_*$-mass $O_A(k^{-A})$ by (3). Substitution in (9) and then (6) gives
$$
 \Lambda_{k,L}\le C_3\left(c-\|\widetilde\mu_j\|_1\right)+O_A(k^{-A})
 \le C_3\left(c-K_j+\|\mu_j-\widetilde\mu_j\|_1\right)+O_A(k^{-A}).
 \tag{10}
$$
Average over $J$ and use (2) and $m\le k+1$. This proves (1), increasing $C'$ if needed to include the finitely many smaller $k$.

## 5. A finite test with two independent clocks

For $t\ge1$ truncate the sum defining $\nu_t$ to odd sources $x<2^{8t}$ and call the resulting finite rational measure $\widehat\nu_t=(\widehat\ell_t,\widehat m_t)$. Then
$$
 \|\widehat\nu_t-\nu\|_1\ll_A t^{-A}\qquad(A>0).
 \tag{11}
$$
In fact on every octave of exponent $h\ge8t$, with exponentially small exceptions in $h$, at least $t+1$ odd departures occur among the first $\lfloor h/2\rfloor$ shortcut steps by the binomial bound, and none of these steps start at a mark by §1. The mass of $B_t$ at each such source is $O(2^{-h/2})$ since the departing state is at least $2^{h/2}$. On exceptions use the bound 1, sum with harmonic source weights over these octaves and apply (3).

Form the finite rational quantity
$$
 U_{t,j}=\|\widehat\ell_t\|_1+
   \sum_a \widehat m_t(a)(1-W_{j+1}(a)).
$$
All its entries are computable by actual forward paths. It is nondecreasing in $j$ at each fixed $t$. By (11) it approximates $\|\widetilde\mu_j\|_1$ to $O_A(t^{-A})$, **uniformly for every forward clock $j$**. Equations (9) and (10) give
$$
 \begin{split}
 \Lambda_{k,L}&\le C_2 \sum_a\widehat m_t(a)g_L(a)+O_A(k^{-A}+t^{-A}),\\
 \Lambda_{k,L}&\le C_3(c-U_{t,j})+O_A(k^{-A}+t^{-A})
              \qquad(0\le j\le k).
 \end{split}
 \tag{12}
$$
The constants in the inverse powers are not evaluated here. The estimates are asymptotic uniform inequalities, so the following implications use unbounded sequences.

* If there are sets of $m\to\infty$ distinct depths with average $K_j\ge c-o(1)$, take $k$ at least the largest chosen depth. Equation (1) gives $\Lambda_{k,3X}=o(1)$.
* If there are $t\to\infty$ and clocks $j=j(t)$ with $U_{t,j}\ge c-o(1)$, take $k\ge\max(t,j)$. The second bound in (12) gives the same conclusion.

Either conclusion proves boundedness by [the checked late-exit criterion](../lean/ATG/LateStay.lean). The second test allows any finite lower approximation to $1-W_{j+1}(a)$ on any selected marks. For example, a repeated state gives a geometric upper bound on the remaining weight via the product around the observed cycle. The proof does not show that the omitted marks have vanishing weight. By (6) and dominated convergence the exact deficit is $\sum_a m_*(a) W_\infty(a)$. The unproved direction is to exhaust that weight by actual absorption. A bound for typical starts cannot discard a fixed mark with positive $m_*$-mass.

## 6. Small decisive checks

[Exact replay](finite_trace.py) · [Data](finite_trace.json) · [Handoff](handoffs/finite-trace.json)

Run `python -B inverse/finite_trace.py --check`. The replay makes the mark decision with integer powers, compares first-mark splitting and resumption against the direct vector at all depths through 32 from all 4,096 odd sources below 8,192, and checks 30,001 occupied depth and site pairs. The longest approach to a mark takes 21 odd departures in this set. A rational test of the ladder identity with primitive $1-2^{-v}$ starting at $v=1$ and forced stop by step 24 gives expected primitive decrease $189361128415/564859072962$ on both sides.

| $t$ | Mark sites at that depth | $U_{t,0}$ | $U_{t,8}$ | $U_{t,128}$ |
|---:|---:|---:|---:|---:|
| 1 | 14 | $[.07644,.07645]$ | $[.33591,.33592]$ | $[.46389,.46390]$ |
| 2 | 1,074 | $[.04345,.04346]$ | $[.23070,.23071]$ | $[.47450,.47451]$ |

Already $U_{1,8}>c$. Thus a finite comparison without its error term fails, even before checking any late exits. A convenient nonnegative equivalent test for large $t$ uses
$$
 1-\frac{U_{t,j}}{\|\widehat\nu_t\|_1}
 =\frac{\sum_a \widehat m_t(a) W_{j+1}(a)}{\|\widehat\nu_t\|_1}.
$$
The denominator tends to $c>0$ by (11). The small-depth values of this ratio cannot be used as estimates of the limiting density without controlling the error. The replay also checks first visits to marks on the short prefixes in §1. At height 14 they occur on 6,367 of 16,384 inputs, so their asymptotic sparsity is a poor approximation at these heights.

The [three controls](harmonic-trace.md#6-tests-and-a-failed-stronger-inequality) explain the importance of the exact map. The shift $-1$ makes the loss at 1 negative. The shift $+5$ invalidates the unrestricted positive inverse formula at 1. A planted exit at 5 alters the conclusion $g_L(a)\le W_{j+1}(a)/c_0$ even with a cap larger than every state visited. For example, 7 is a mark whose true path goes through 5 into the cycle of 1, so its weight tends to zero while its planted exit label remains 1.

## 7. Prior inputs and scope

The starting trace balance, absolute variation of increments and limiting slope have direct predecessors in [Principia n-11bdcbd5b3 §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11bdcbd5b3), [its companion pp. 7–9](https://principia-math.com/api/ws/files/d0d98174a4d68163bac70ff37528e775#page=7), [n-80477cea9b](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-80477cea9b) and [Weaver 176, Theorems 1–2](https://rstation.ai/problems/collatz/papers/176). See [normalizations and attribution](harmonic-trace.md). The finite cap proof combines the first failed parity test, a stopped measure with time and site moments, restoration at the actual marked integers, and the [descending ladder comparison](../rigidity/cap-flux.md#1-a-positive-integral-of-octave-means). It uses [Tao, Proposition 7.3, (7.10)](https://arxiv.org/pdf/1909.03562#page=35) through the linked clock argument.

Mali's local corpus query “Collatz stopped renewal hitting distribution Syracuse harmonic measure odd clock sparse stopping exceptional logarithmic moments” identified [Terras on stopping times](https://doi.org/10.4064/aa-30-3-241-252) as historical background. The local index used only abstracts and citations. No priority claim or formalization of (1)–(12) is made.
