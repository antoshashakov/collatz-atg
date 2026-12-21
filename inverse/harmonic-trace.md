# A positive integer trace with summable variation

**Prior results and scope.** [Principia n-11bdcbd5b3, §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11bdcbd5b3) and its companion [A ternary test for escape, pp. 7–9, (11)–(13)](https://principia-math.com/api/ws/files/d0d98174a4d68163bac70ff37528e775#page=7) already give the balance, summable variation of the weighted integer vectors, the finite-depth signed difference and the limiting slope below. For $n\ge1$, that paper uses $h_n=(2/3)\rho_n$ on units, $B_n=(2/3)K_n$ and restricts to odd units. Its $M_n$ truncates at $3^n$. Extending the sum through $2\cdot3^n$ costs $O(1)$, since a full period has bounded mean and these extra denominators exceed $3^n$. The slope here is therefore $3/2$ times the slope there.

[Weaver, Ternary harmonic moments and Collatz orbit occupation, Theorems 1–2](https://rstation.ai/problems/collatz/papers/176) gives the full-period slope and total variation convergence of precisely these stopping-location measures, including their limiting mass. See also [Principia n-80477cea9b](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-80477cea9b) for a pointwise analysis over the whole ternary ring, the finiteness at positive integer targets and the special role of exceptional forward paths.

Below we rederive the trace results by integrating one recurrence for the complete sequence of rewards, and give a separate Dirichlet-series proof of the signed difference. We use the result to bound the **actual finite-cap late error** uniformly in the caps. The integer enclosures in §6 rule out the stronger pointwise sign test at depth 13.

**Boundedness only. Paper theorem.** Use the odd map $Sx=(3x+1)/2^{e(x)}$, $e(x)=v_2(3x+1)$, on positive odd integers. Let $G_i$ be independent gaps with $\Pr(G_i=e)=2^{-e}$ for positive $e$. Put $D_i=\sum_{j\le i}G_j$ and form the usual ternary cylinder density
$$
 \rho_n(y)=3^n\Pr\left\{\sum_{i=1}^n 3^{i-1}2^{-D_i}
                       \equiv y\pmod{3^n}\right\},
 \qquad \rho_0(y)=1 .
$$
The gap law here has mean two. The [squared inverse trace](trace-rank.md) uses a different law. Define the positive measure on **all positive odd integers**
$$
 \mu_n(y)=\frac{\rho_n(y)}{y(3y+1)},\qquad
 K_n=\sum_{y\ \mathrm{odd},\ y>0}\mu_n(y),\qquad
 c=\tfrac12\ln(4/3).
$$
Then
$$
 \boxed{\quad
 \sum_{n\ge0}\|\mu_{n+1}-\mu_n\|_1<\infty,\qquad
 K_n\longrightarrow K\le c.
 \quad} \tag{1}
$$
Moreover for the actual late mass $\Lambda_{k,L}$ of [the formal criterion](../research/late.md), with $L\ge3\cdot2^k$,
$$
 \boxed{\quad
 \limsup_{k\to\infty}\ \sup_{L\ge3\cdot2^k}\Lambda_{k,L}
 \ll c-K .
 \quad} \tag{2}
$$
In particular for **any** $B_n\to\infty$, however slowly,
$$
 \limsup_{n\to\infty}\sum_{\substack{1\le y\le B_n\\y\ \mathrm{odd}}}
                   \frac{\rho_n(y)}{y(3y+1)}
 \ \ge\ \tfrac12\ln(4/3)
 \quad\Longrightarrow\quad \text{noDivergentOrbit}.
 \tag{3}
$$
The sums in (3) are finite, with the exact rational cylinder law. The unproved direction is the **lower** bound in (3). The reverse inequality follows from (1). If every orbit is bounded, equality follows from the proof even with nontrivial cycles. At the level of an upper estimate the gap is the single nonnegative scalar $c-K$. The construction controls the total contribution of exits, including one exceptional component.

## 1. Local rewards use the same positive integer at both places

For odd $x>0$ put
$$
 w(x)=\frac{3x}{3x+1},\quad W_n(x)=\prod_{i<n}w(S^i x),\quad
 R_n(x)=W_n(x)(1-w(S^n x))\delta_{S^n x},
$$
where $\delta_y$ is unit mass at $y$. For even positive $x$ define $R_n(x)$ and $W_n(x)$ by first removing all initial factors of 2. The relation
$$
 \sum_{n\ge0}\|R_n(x)\|_1=1-W_\infty(x),\qquad
 W_\infty(x)=\lim_n W_n(x)
 \tag{4}
$$
is telescoping.

For each odd $y$ the positive integer $x_e=(2^e y-1)/3$ is an admissible odd predecessor exactly when it is integral. At every reverse step the weight factor $3\cdot2^{-e}/y$ equals $w(x_e)/x_e$. The ternary congruence in the definition of $\rho_n$ is precisely the test that every such division is integral. Applying the observation step by step gives
$$
 \frac{\rho_n(y)}{y}=\sum_{S^n x=y,\ x\ \mathrm{odd}}\frac{W_n(x)}x,\qquad
 \mu_n=\sum_{x\ \mathrm{odd}}\frac{R_n(x)}x .
 \tag{5}
$$
For each fixed $n$ the total mass is finite since $\rho_n\le3^n$.

A bounded orbit has $W_\infty=0$ by iteration of a finite cycle. For an unbounded orbit $W_\infty\ge c_0>0$ with an absolute constant. Indeed the [reciprocal packing estimate](trace-rank.md#2-reciprocal-summability-for-an-individual-path) bounds the sum of reciprocals along any simple trajectory by an absolute constant. Use $\ln(1+1/(3x))\le1/(3x)$ and note that an unbounded trajectory is simple.

## 2. A summable error over all times and sites

Use base-two logarithms for height. Write $\gamma=\log_2 3$, and for every real $v$ let
$$
 P_n(v)=2^{-v}\sum_{2^v\le x<2^{v+1}} R_n(x),\qquad P_{-1}(v)=0.
$$
The denominator is the real length, including on fractional octaves. Integrating (5) exactly gives
$$
 \int_{\mathbb R}P_n(v)\,dv
 =\frac1{\ln2}\sum_{x\ge1}\frac{R_n(x)}x
 =\frac2{\ln2}\mu_n .
 \tag{6}
$$
Every positive odd $x$ contributes through $2^a x$ for $a\ge0$.

Define
$$
 E_n(v)=P_n(v)-\tfrac12 P_n(v-1)-\tfrac12 P_{n-1}(v+\gamma-1).
$$
For large $v$ and every fixed $A>0$ we claim
$$
 \sum_{n\ge0}\|E_n(v)\|_1\ll_A v^{-A}.
 \tag{7}
$$
This estimate prices a **single** complete sequence of errors at every starting scale.

On even inputs split off the halving exactly, using $R_n(2z)=R_n(z)$. At odd inputs $x=2z+1$, the time-zero mass is $1/(3x+1)$, and later measures are $w(x) R_{n-1}(3z+2)$. By (4) the total cost of deleting the time-zero mass and replacing $w(x)$ by 1 is $O(2^{-v})$ per normalized starting distribution. This leaves comparison of the progression $3z+2$ with its full interval. Rounding the endpoints in either term costs $O(2^{-v})$ by the same bound.

Use the [matched-progression comparison](../rigidity/local-transport.md#2-a-uniform-local-mean-identity) for one extra trit, without a cap. Its input is the [joint estimate derived from Tao (7.10)](../atg/tao-clock.md). The proof couples progressions through the same number of odd departures to the same terminal integer except on a set of mass $O_A(v^{-A})$. It runs for at most half the available binary digits, so both paths stay above $2^{v/2-O(1)}$ until the match. Their total reward before matching is $O(v2^{-v/2})$ per path by (4). Their remaining measures are identical after a common shift in odd time, up to the two incoming weight factors which differ from 1 by at most the same quantity. On unmatched paths apply (4) again. This proves (7) in $\ell^1$ over both time and integer site.

## 3. The variation and the exact missing mass

Fix large $V$ and put $Q_n(V)=\int_V^\infty P_n(v)\,dv$. Integrating the recurrence and moving half the $Q_n$ term to the left gives
$$
 Q_n(V)-Q_{n-1}(V)=
 \int_{V-1}^V P_n(v)\,dv
 -\int_V^{V+\gamma-1}P_{n-1}(v)\,dv
 +2\int_V^\infty E_n(v)\,dv.
 \tag{8}
$$
Set $Q_{-1}=0$. All integrals for a fixed $n$ converge by (6). Each boundary term has summable norms in $n$ by (4), and the last term does also by (7). Moreover
$\sum_n\|\int_{-\infty}^V P_n\|_1<\infty$ for fixed $V$, since only finitely many starts occur. Consequently (6) gives the summable variation claimed in (1) and a limit $\mu$ in $\ell^1$. In particular $Q_n(V)\to2\mu/\ln2$ and the truncated sums in (3) converge to $K=\|\mu\|_1$.

Write $H(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}W_\infty(x)$, so
$\sum_n\|P_n(v)\|_1=1-H(v)+O(2^{-v})$. Take total signed mass in (8) and sum from $n=0$ to infinity. Uniformly for large $V$ and each $A>1$ this yields
$$
 \frac{2K}{\ln2}=2-\gamma
       -\int_{V-1}^V H(v)\,dv
       +\int_V^{V+\gamma-1}H(v)\,dv
       +O_A(V^{1-A}).
$$
Average this identity over $V\in[U,2U]$. The two translated integrals give the mean of $H$ on that interval multiplied by their respective lengths, up to $O(1/U)$. Thus
$$
 \boxed{\quad
 c-K=c\lim_{U\to\infty}\frac1U\int_U^{2U}H(v)\,dv\ \ge0 .
 \quad}\tag{9}
$$
This is a weighted defect from unbounded starts. If one exists, the positive predecessor argument gives a positive density in large prefixes, and hence a positive logarithmic mean. We give the finite-error comparison next.

## 4. Upper estimate on the true cap error

Write $d(x)$ for the unboundedness indicator. By §1, $d(x)\le W_\infty(x)/c_0$. For every fixed large $v$ and each $A>0$ the [delayed comparison and positive integral](../rigidity/cap-flux.md#2-changing-the-cap-at-a-delayed-date) imply
$$
 \limsup_{k\to\infty}\ \sup_{L\ge3\cdot2^k}\Lambda_{k,L}
 \ll \int_{v-1}^v H(w)\,dw+O_A(v^{-A}).
 \tag{10}
$$
Indeed put $g_L=\mathbf1_{\tau_L<\infty}$ for shortcut exits above $L$. Each late start contributes 1 to $g_L$ after a delay of a quarter of the octave exponent. Bound the multiplicity by $N$ and work on the two covering octaves. Apply equations (4) and (2) of that comparison, as in [the minimum proof](minimum-tail.md#3-removing-all-dependence-on-the-height-of-the-initial-window). The resulting upper is $C\mathcal F_v(g_L)+O_A(v^{-A})+o(1)$ uniformly in $L$. Since the interval is fixed and $L\ge3\cdot2^k$, its finitely many labels tend uniformly to $d$. The positive integral is at most the integral of the full octave means from $v-1$ to $v$. Replacing the integer denominators by interval lengths loses $O(2^{-v})$. This proves (10).

Average (10) over $v\in[U,2U]$, then use (9). This proves (2), hence the implication (3) by [the checked late criterion](../lean/ATG/LateStay.lean). A uniform lower for an unspecified part of the positive trace is insufficient. The threshold is exactly $c$.

## 5. A one-period formulation and an exact balance

There is a second test in which each nonnegative term is priced with only one reciprocal power. Let $M=3^n$ and define
$$
 I_n=\sum_{y>0\ \mathrm{odd}}\frac{\rho_n(y)-1}{y}.
$$
This sum in increasing order converges since a period of $M$ odd representatives has zero signed sum. Then
$$
 I_{n+1}-I_n=c-K_n,\qquad
 \boxed{\quad
 \frac1n\sum_{\substack{1\le y<2\cdot3^n\\ y\ \mathrm{odd}}}
         \frac{\rho_n(y)}{y}
 \ \longrightarrow\ \tfrac12\ln 3+c-K .
 \quad}
 \tag{11}
$$
For the limit, replacing $I_n$ by its first period costs $O(1)$ uniformly in $n$. On the period indexed by $a\ge1$, subtract the same reciprocal $1/(2Ma)$ from every weight. The absolute deviations are at most $O(1/(M a^2))$ and the period has total absolute signed mass at most $2M$. Sum over $a$. The unweighted-density harmonic sum in the first period is $\tfrac12\ln M+O(1)$. Now telescope.

To prove the difference identity, for $s>0$ put
$$
 Z_n(s)=\sum_{y>0\ \mathrm{odd}}\rho_n(y)y^{-1-s}.
$$
The difference $Z_n(s)-Z_0(s)$ tends to $I_n$ by summation by parts. Let $e=e(y)$ and use (5). Then
$$
 Z_{n+1}(s)-Z_n(s)
 =\sum_y\rho_n(y)y^{-1-s}\big[(2^e/3)^s w(y)^{1+s}-1\big].
$$
Replacing $w(y)^{1+s}$ by 1 removes a term tending to $-K_n$, since $2^e\le3y+1$ and $1-w(y)^{1+s}\le 2/(3y+1)$ for $0<s\le1$. In the remaining sum, for fixed $e$ the exact valuation condition has density $2^{-e-1}$ among all integers. It is a single odd residue modulo $2^{e+1}$, independent of a full period modulo $3^n$ by the Chinese remainder theorem. Thus
$$
 s\sum_{e(y)=e}\rho_n(y)y^{-1-s}\to 2^{-e-1}.
$$
Passing this limit through the sum in $e$ is valid at each fixed $n$. The first positive representative is at least $(2^e-1)/3$ and the spacing is $2^{e+1}$. The integral test and $\rho_n\le3^n$ bound the contribution including the factor $(2^e/3)^s-1$ by $O_n((1+e)2^{-e})$ in absolute value. The resulting sum $\sum_{e\ge1}2^{-e-1}\ln(2^e/3)$ equals $c$, proving (11).

In particular the simpler upper $I_n\le o(n)$ along one unbounded sequence would suffice. The proof yields an unconditional bound $I_n\le cn$, with the entire loss from throwing away $K_j$ visible. A bound for the full ternary mean, where the reciprocal weight is absent, does not control $I_n$.

## 6. Tests and a failed stronger inequality

[Integer verifier](harmonic_trace.py) · [Enclosures](harmonic_trace.json) · [Handoff](handoffs/harmonic-trace.json)

Run `python -B inverse/harmonic_trace.py --check`. The gap sum obeys the short recurrence
$$
 2\rho_n(y)=\rho_n(2y)+3\mathbf1_{y\equiv2\bmod3}\rho_{n-1}((2y-1)/3).
$$
The first gap contributes the indicated extra term. All larger gaps are obtained from the law at $2y$ by increasing the first gap by one. Doubling cycles through the units modulo $3^n$ with period $P=2\cdot3^{n-1}$ since $v_3(4^{3^j}-1)=j+1$ by cubing. Thus one may solve for the first entry with denominator multiplier $2^P-1$ and take a circuit of the remaining entries. The code does this exactly through depth eight and compares to direct gap classes through depth five.

At depths 9 through 13 it traverses the cycle backwards twice with downward rounding in units of $2^{-44}$. Starting at zero loses at most $3^n 2^{-P}$ after one circuit. If the previous depth has error at most $E$ units, the new error after that circuit and thereafter is at most $3E+3$ units by the geometric series. For $K_n$ the omitted periods from index $a=A\ge1$ onward have nonnegative mass at most $(1+1/A)/(12\cdot3^n A)$ by the integral test. The data also compare the recurrence for $I_n$ against direct signed periods with a rigorous remainder through depth eight.

| $n$ | Enclosure for $K_n$ | First signed period of $I_n$ |
|---:|---:|---:|
| 1 | $[0.299887,0.299896]$ | $[-0.13334,-0.13333]$ |
| 8 | $[0.214134,0.214145]$ | $[-1.10501,-1.10500]$ |
| 11 | $[0.165965,0.165967]$ | $[-1.26151,-1.26150]$ |
| 12 | $[0.152466,0.152467]$ | $[-1.28364,-1.28363]$ |
| 13 | $[0.143172,0.143174]$ | $[-1.29237,-1.29236]$ |

Since $0.143841<c<0.143842$, **$K_n\ge c$ at every depth is false**, as is monotonicity of the discrepancy $I_n$. A viable proof must allow finite dips and establish recovery in the limit. Summable variation does not give its limit by itself.

**Why the exact dynamics matter.** Under $3x-1$ the gap-one branch at 1 contributes $(3/2)^n$ at depth $n$ and the weights are expansive. Under $3x+5$ the legal trit branch at $y=1$, gap one, has negative source $-1$, so positive integer inversion no longer follows automatically. A terminal planted at 5 deletes a true gap-four predecessor of 1, with one-step density contribution $3/16$, while leaving the trit calculation for the unmodified map unchanged. These tests check the points where the upper estimate needs more than parity counts.

## 7. Prior inputs

Mali's local query “Syracuse ternary law harmonic sum reciprocal trace density Collatz odd gap tilted loss drift” was used for context. See [Tao's high-frequency estimate](https://arxiv.org/pdf/1909.03562#page=35), [the discussion of predecessor-density bounds](https://rstation.ai/r/collatz/posts/16) and [the trit law with an added one-sided clock](https://rstation.ai/problems/collatz/papers/324/v1). The convergence in (1) concerns ordinary positive integers with the specific reciprocal kernel in (5). It uses no assertion that a Haar representative is typical of a small positive integer. The guarded variants of the actual matrix probabilities and the [fixed-date upper](exit-clock.md) measure the same bottleneck at a specified clock.
