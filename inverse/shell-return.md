# A single interval and one trit depth

**Boundedness only. Paper result.** The positive representatives that need to be tested can be confined to one interval $[Y,3Y/2)$. The trit depth may be much larger than $Y$. It is enough to examine one row of the geometric trit law and use a finite return clock on that interval. The test ignores every ordinary-sized entry. It also suppresses repeated counts from cycles.

Use the [geometric gap density](harmonic-trace.md) $\rho_n$, with $\Pr(G=e)=2^{-e}$ for $e\ge1$, and the positive odd successor $Sx=(3x+1)/2^{v_2(3x+1)}$. Let
$$
 \mathcal J_Y=[Y,3Y/2)\cap(2\mathbb Z+1),\qquad
 g_Y(y)=\inf\{i\ge1:S^i y\in\mathcal J_Y\}
$$
with $\inf\varnothing=\infty$. For a fixed $0<\theta<1$ call an entry heavy at depth $n$ when $\rho_n(y)\ge Y^\theta$. Put
$$
 \boxed{\quad B(Y,n)=\sum_{\substack{y\in\mathcal J_Y\\\rho_n(y)\ge Y^\theta}}
          \frac{\rho_n(y)}{y}\frac{\min(g_Y(y),n)}n .\quad}
 \tag{1}
$$
Only the first $n$ odd steps are needed to evaluate the return factor. The density is the exact rational finite trit law. One may use $\theta=1/2$ throughout.

**Single row.** For $X=2^k,\ N=X/32,\ L\ge3X$ let $\Lambda_{k,L}$ be the normalized [late-exit count with the true overlap multiplicities](../research/late.md). Uniformly over large integers $Y$ and $k\ge n\ge Y^{0.96}$,
$$
 \boxed{\quad
 \Lambda_{k,L}\le C B(Y,n)+O_{\theta,A}((\ln Y)^{-A})
 \quad(A>0).
 \quad}\tag{2}
$$
The coefficient $C$ is absolute. If every positive trajectory is bounded then $B(Y,n)\to0$ uniformly in $n\ge Y^{0.96}$. Thus proving $B(Y,n)=o(1)$ on **one** sequence with $Y\to\infty$ and $n\ge Y^{0.96}$ would settle boundedness by [the formal implication](../lean/ATG/LateStay.lean) with $k=n$, $L=3X$. The choice $Y=n$ is permitted. So is $Y=\lfloor n^{1.04}\rfloor$, or any sequence tending to infinity more slowly than $n$.

**Averaged version with the exact defect.** Change the return price to an indicator and set
$$
 \boxed{\quad
 A(Y,n)=\frac1n\sum_{j=0}^{n-1}
 \sum_{\substack{y\in\mathcal J_Y\\\rho_j(y)\ge Y^\theta}}
      \frac{\rho_j(y)}{y}\mathbf1_{g_Y(y)>n-1-j}.
 \quad}\tag{3}
$$
The same upper (2) holds with $A(Y,n)$ in place of $B(Y,n)$. For $Y\to\infty,\ n\ge Y^{0.96}$,
$$
 \boxed{\qquad
 A(Y,n)\longrightarrow
 \frac12\ln(4/3)-\lim_{j\to\infty}
  \sum_{y>0\ \mathrm{odd}}\frac{\rho_j(y)}{y(3y+1)} .
 \qquad}\tag{4}
$$
The averaging identity counts each initial contribution only at its last visit before the cutoff. The question left open is an **upper** on the resulting positive sum. In (1) and (3) even one exceptional starting integer can produce a contribution bounded away from zero.

## 1. A finite crossing from almost every unit of exit mass

Use [the first-mark construction](finite-trace.md). The mark measures $m_t$ charge surviving mass exactly when an odd source first meets a marked odd integer $a$ at odd time $t$. The mark set consists of 1 and those odd $x\ge3$ whose shortcut trajectory fails to reach $\le x^{49/50}$ at the test time $\lfloor\log_2 x\rfloor$. The limit $m_*$ is positive. We use four proved paper estimates from that construction and [its periodic version](periodic-trace.md#2-the-contribution-before-the-first-mark).

1. For $x>0$ odd let $q_j(x)=\rho_j(x)/x$, $w(x)=3x/(3x+1)$ and $W_i(x)=\prod_{u<i}w(S^u x)$. Then
$$
 q_j=p_j+\sum_{t+i=j}\sum_a m_t(a)W_i(a)\delta_{S^i a}.
 \tag{5}
$$
Here $p_j\ge0$ is the part still unmarked at time $j$, and $\delta_y$ is unit mass at $y$.
2. For every $p,q\ge0$,
$$
 \sum_{t,a}(1+t)^p(1+\ln a)^q |m_t(a)-m_*(a)|<\infty,
 \qquad
 \sum_a(1+\ln a)^q m_*(a)<\infty.
 \tag{6}
$$
In particular $\overline m(a)=\sup_t m_t(a)$ has all the same finite log moments.
3. With $b_L$ the bit for staying inside the cap and $G_L=1-b_L$, [the finite cap comparison (9)](finite-trace.md#4-returning-to-the-actual-finite-cap) gives
$$
 \Lambda_{k,L}\le C_0\sum_a m_*(a)G_L(a)+O_A(k^{-A}).
 \tag{7}
$$
Also, [the increasing approximation (6)](finite-trace.md#3-restoring-the-original-trajectories) identifies the right side of (4) with $\sum_a m_*(a)W_\infty(a)$, where $W_\infty=\lim W_i$.
4. The part still unmarked in (5) is uniformly close in the interval to a short trit law. The exact estimate is given in §2.

**Crossing time.** On a segment of distinct shortcut states the number of states through $Y$ is $O(Y^{0.955})$, by [the elementary packing argument](../atg/late-trace.md#3-which-representatives-can-matter). For clarity, write $P(R)$ for the supremum over all such segments and take $R=2^h$. Fix $p<\log_3 2$ so close to that threshold that $H_2(p)<0.955$, where $H_2$ denotes binary entropy. Discard at most the final $h$ starts and at most $2^{h H_2(p)}$ starts with more than $ph$ odd bits, by parity lifting. All remaining images at distance $h$ are distinct and at most $3^{ph}+(3/2)^h$. Thus
$$
 P(R)\le h+R^{H_2(p)}+P(3^{ph}+(3/2)^h).
$$
Round the last argument up to the next dyadic integer, which is at most $R^\xi$ for some $\xi<1$ at sufficiently large $R$. Induction proves the claimed bound. Summing the reciprocal over dyadic shells gives a uniform constant on any distinct segment, hence $W_i\ge c_0>0$ there by $-\ln w(x)\le1/(3x)$.

Fix a mark $a<Y$ with $G_L(a)=1$. The first $n$ odd departures are inside the cap, including their intervening shortcut states, since $(Y+1)(3/2)^n=o(2^k)$ uniformly for $k\ge n\ge Y^{0.96}$. This entire part of its trajectory is simple because a repeat would prevent the later exit. It has a first visit to $\mathcal J_Y$ by odd time $i_0\le C_4Y^{0.955}$. Indeed the packing bound forces an odd state at least $Y$, and the first such state has a preceding odd integer $z\le Y-1$, so it is at most $(3z+1)/2<3Y/2$. In particular $i_0<n/4$ for all sufficiently large $Y$.

The same crossing conclusion holds on an unbounded trajectory without any cap. All bounds here use the actual positive integer dynamics. Density over the full trit period does not determine the mass in this interval.

## 2. Why the ordinary part can be discarded

For $b=\lfloor\sqrt{\log_2 Y}\rfloor$ we have, for every $A>0$,
$$
 \sup_{j\ge b}\sum_{y\in\mathcal J_Y}|p_j(y)-q_b(y)|
 \ll_A(\ln Y)^{-A}.
 \tag{8}
$$
Here the approximation is over **all individual entries in the interval at once**. To verify it, the proof of [the signed pre-mark estimate (5)–(6)](periodic-trace.md#2-the-contribution-before-the-first-mark) splits $d_i=p_{i+1}-p_i$ at $Q_i=3^{i+1}$. It shows that $\sum_i(1+i)^A\|\mathbf1_{y\le Q_i}d_i\|_1<\infty$ for every $A>0$. On any part of the interval above $Q_i$, the removed mark terms have the same rapid bound by (5) there. The remaining trit difference has absolute sum on a period $O_A(Q_i(1+i)^{-A})$ by [Tao, Proposition 1.14](https://arxiv.org/pdf/1909.03562#page=11). Cover the interval by $O(1+Y/Q_i)$ periods and divide by $Y$, using $Q_i<3Y/2$ whenever this part is nonempty. This gives $O_A((1+i)^{-A})$ for the norm of $d_i$ on $\mathcal J_Y$, uniformly in $Y$. Sum from $i=b$ with a larger exponent. Finally a term of $q_b-p_b$ in this interval needs $a+1\ge Y(2/3)^b$, and all $b+1$ possible dates are covered by (6). This proves (8).

Two consequences will be used.

* On the heavy entries, for any prices $0\le f(y)\le1$,
$$
 \sum_{\mathrm{heavy}} f(y)p_j(y)
 \le Y^{-\theta/2}\sum_{\mathrm{heavy}} f(y)q_j(y)+O_{\theta,A}((\ln Y)^{-A}).
 \tag{9}
$$
Indeed $\sup\rho_b\le2^b\le Y^{\theta/2}$ for large $Y$. For $j<b$ there are no heavy entries by the same bound.
* The unmarked part has the ordinary trit mean in the interval, uniformly in the depth,
$$
 \sum_{y\in\mathcal J_Y} y p_j(y)
 =|\mathcal J_Y|+O_A(Y(\ln Y)^{-A}).
 \tag{10}
$$
For $j\ge b$ this follows from (8) by summing $\rho_b$ on the odd progression through the interval. Its period is $3^b$, with mean one and total mass $3^b$ on a period. For $j<b$ use $\rho_j$ directly and the same tail argument for $q_j-p_j$.

## 3. Return gaps on a single row

Write $u(y)=\min(g_Y(y),n)/n$. For any path $y_i=S^i a$,
$$
 \sum_{\substack{0\le i\le n\\y_i\in\mathcal J_Y}} u(y_i)\le 2.
 \tag{11}
$$
Successive finite gaps through the last visit telescope to at most $n$, and the last price is at most 1. If a first visit occurs at $i_0<n/4$, then
$$
 \sum_{\substack{0\le i\le\lfloor n/2\rfloor\\y_i\in\mathcal J_Y}}u(y_i)\ge1/4 .
 \tag{12}
$$
The final included gap covers the time through $\lfloor n/2\rfloor+1$ or is truncated to $n$.

For the lower estimate on $B(Y,n)$ keep only the marked portion of (5) and only $i\le\lfloor n/2\rfloor$. Omission of the light entries in this sum costs $O_{\theta,A}((\ln Y)^{-A})$. To see it, put $H=Y^{(1-\theta)/2}$. For $a\le H$, any single term $m_{n-i}(a)W_i(a)$ landing on a light entry is at most the full $q_n(y_i)<Y^{\theta-1}$. Summing the prices by (11) costs at most $2H Y^{\theta-1}$. For larger $a$ the cost is at most $2\sum_{a>H}\overline m(a)$ by the same inequality and (6).

Now replace $m_{n-i}$ by $m_*$ for $i\le\lfloor n/2\rfloor$. This costs $O_A(n^{-A})$ by the time moments in (6). For $a<Y$ with $G_L(a)=1$, the uniform weight lower bound and (12) give a contribution at least $c_0m_*(a)/4$. By (6) the total mass of larger marks is negligible. Together with (7) this proves (2).

For the converse, the full marked part in (1) is bounded by $2\sum_a\overline m(a)$ by (11). Each fixed mark has no visit to $\mathcal J_Y$ once $Y$ exceeds the maximum of its orbit, if that orbit is bounded. Under boundedness this part therefore vanishes by dominated convergence, uniformly in $n$. The unmarked part can be absorbed by (9), proving the converse. The argument permits arbitrary additional bounded cycles.

## 4. A last-visit identity for the exact defect

For $s\ge1$ let $\ell_s(a)$ be the last index $0\le i<s$ with $S^i a\in\mathcal J_Y$. A missing index contributes zero in expressions containing it. Then
$$
 \boxed{\quad
 A(Y,n)=\frac1n\sum_{s=1}^n\sum_a m_*(a)
                 W_{\ell_s(a)}(a)\mathbf1_{\ell_s(a)\ \mathrm{exists}}
          +O_{\theta,A}((\ln Y)^{-A}).
 \quad}\tag{13}
$$
To prove this, first insert only the marked terms of (5) into (3) and ignore the heavy-entry condition. A fixed $t,a$ contributes at most once. Indeed its term at $j=t+i$ survives precisely when $i=\ell_{n-t}(a)$. Thus the unrestricted marked average is bounded by $\sup_t\|m_t\|_1$. The light terms cost $O_{\theta,A}((\ln Y)^{-A})$ by splitting $a\le H$ and $a>H$ as before, now using at most one contribution per mark per $t$. The unmarked portion can be absorbed by (9) after averaging, first bounding $A(Y,n)$ by an absolute constant for sufficiently large $Y$. Finally the replacement $m_t\to m_*$ costs $O(1/n)$ by (6), proving (13).

If $G_L(a)=1$ and $a<Y$, the visit in §1 ensures at least half the indices $s$ have a last visit, always on the simple part of the path. Therefore (13) and (7) prove (2) with $A(Y,n)$ on the right.

For a fixed bounded mark the inner term eventually vanishes as $Y\to\infty$. For a fixed unbounded mark all but $O(Y^{0.955})=o(n)$ indices $s$ have a last visit. Its date is at least the first crossing date, which tends to infinity. Consequently the average weight tends to $W_\infty(a)$. Apply dominated convergence with $\sum_a m_*(a)\le c$ to prove (4).

## 5. An ordinary mean and a Shannon entropy test

There are also tests with no explicit threshold $\theta$. First, an unweighted sum on this same short interval gives the sufficient upper
$$
 \Lambda_{k,L}
 \le C\left(\frac1{|\mathcal J_Y|}\sum_{y\in\mathcal J_Y}\rho_n(y)-1\right)
                 +O_A((\ln Y)^{-A}).
 \tag{14}
$$
Indeed the unmarked baseline is (10). For the marked excess, retain just the first crossing for each exiting $a<Y$ in (5) at $j=n$. Its index $i_0<n/4$ permits $m_{n-i_0}(a)$ to be replaced by $m_*(a)$, at total cost $O_A(n^{-A})$ after dividing by the interval size, by (6). The factor $y/|\mathcal J_Y|$ at these crossings is bounded below. Now apply (7). This condition on the mean through a single short interval is only asserted to be sufficient. Uncontrolled repetitions can make the raw sum large.

For a test equivalent to boundedness, interpolate two trit rows using the return prices $u$ from §3,
$$
 v(y)=(1-u(y))\rho_b(y)+u(y)\rho_n(y),\quad
 Z=\sum_{y\in\mathcal J_Y} v(y),\quad
 \pi(y)=v(y)/Z,\qquad b=\lfloor\sqrt{\log_2 Y}\rfloor .
$$
Thus $v$ uses nonnegative weights with no orbit classification. Then $Z\asymp Y$ uniformly and
$$
 \boxed{\quad
 \Lambda_{k,L}\le C\,
 \frac{1+\ln|\mathcal J_Y|-\mathcal H(\pi)}{\ln Y},
 \qquad \mathcal H(\pi)=-\sum_y\pi(y)\ln\pi(y).
 \quad}\tag{15}
$$
Use $0\ln0=0$. Boundedness implies $\mathcal H(\pi)=\ln|\mathcal J_Y|-o(\ln Y)$ uniformly for $n\ge Y^{0.96}$. Thus maximal leading-order Shannon entropy on one sequence suffices and is necessary. No assumption on a binary entropy rate of an individual orbit appears here.

To prove this, (5) and (8) give
$$
 v(y)=\rho_b(y)+u(y)y(q_n(y)-p_n(y))+e(y),
 \qquad
 \sum_{y\in\mathcal J_Y}|e(y)|\ll_A Y(\ln Y)^{-A}.
 \tag{16}
$$
The second term is positive and has total $O(Y)$ by (11) and the summability of $\overline m$. The first term sums to $|\mathcal J_Y|+O(3^b)$. In particular $Z\asymp Y$.

Consider the finite set
$$
 \mathcal V=\mathcal J_Y\cap
  \bigcup_{a\le Y^{0.02},\ a\ \mathrm{odd}}\{S^i a:0\le i\le n\}.
$$
For each start, stop when the first repeated shortcut state occurs, as no new states are then possible. The packing argument of §1 bounds the number of different points in this interval by $O(Y^{0.955})$, giving $|\mathcal V|\ll Y^{0.975}$. The part of the second term of (16) off $\mathcal V$ has total $O_A(Y(\ln Y)^{-A})$ by (11) and the log moments of $\overline m$. Conversely, (12) captures the same positive fraction of each exiting mark through $Y^{0.02}$ as in §3. Dropping the remaining marks in (7) costs $O_A((\ln Y)^{-A})$. Hence
$$
 \Lambda_{k,L}\le C\pi(\mathcal V)+O_A((\ln Y)^{-A}).
$$
Splitting entropy according to membership in $\mathcal V$ gives
$$
 \ln|\mathcal J_Y|-\mathcal H(\pi)\ge
 \pi(\mathcal V)\ln\!\left(\frac{|\mathcal J_Y|}{\max(1,|\mathcal V|)}\right)-\ln2
 \ \ge\ 0.025\,\pi(\mathcal V)\ln Y-O(1).
$$
This proves (15).

Under boundedness, the second term of (16) has total $o(Y)$ by (11) and dominated convergence as before. Thus $\pi$ is within $o(1)$ in total variation of the normalized $\rho_b$ row on the interval. That row has entropy at least $\ln|\mathcal J_Y|-O(1+b)$ by its maximum probability. Moving total variation $\epsilon$ on a finite set of size $s$ can change entropy by at most $\ln2+\epsilon\ln s$. To see it, couple the laws with mismatch probability $\epsilon$, then condition on the mismatch indicator and the first draw. The entropy cost is at most the entropy of that indicator plus the contribution from mismatches. Interchanging the laws proves the assertion in both directions. This finishes the converse.

The same proof shows that $Z/|\mathcal J_Y|\to1$ on a single sequence is a second equivalent test. The finite weights require the exact positive representatives of the deep row. Replacing them by Haar averages would erase the possible concentration on $\mathcal V$.

## 6. Computing the tests without enumerating $3^n$ residues

There is a uniform approximation with a separate small integer parameter $r\ge1$. It costs $O((n+r)2^{8r})$ odd steps and mark queries. The approximation error is
$$
 O_{\theta,A}\big((\ln Y)^{-A}+r^{-A}\big).
 \tag{17}
$$
This is an asymptotic estimate with unevaluated constants, and is independent of whether any starting path diverges. To use a polylogarithmic number of sources one can take $r=\lceil\log_2\log_2 Y\rceil$. This does not give a finite certification of the limiting upper bound.

Start from every positive odd $x<2^{8r}$. If it first hits a mark $a$ at odd depth $t\le r$, add $W_t(x)/x$ to a table $M_t(a)$. Empty entries are zero. Write $M_t=M_r$ for $t>r$. By [the finite trit comparison (11)](finite-trace.md#5-a-finite-test-with-two-independent-clocks) and (6),
$$
 \sum_a \sup_{t\ge0}|M_t(a)-m_t(a)|\ll_A r^{-A}.
 \tag{18}
$$
In detail, for $t\le r$ the missing masses from $x\ge2^{8r}$ sum over **all** such $t$ to $O(e^{-c_1 r})$ for some $c_1>0$. The same dyadic argument as in that comparison shows that at least $r+1$ odd departures occur before half the available digits are used, with no early mark, except for exponentially small mass in each octave exponent $h\ge8r$. At $t>r$ use the truncation at $r$ and bound the supremum of $|m_t-m_r|$ by the sum of absolute increments from $r$ onward, which has the claimed bound by (6).

For (1) compute the sum
$$
 \widehat B_r=\sum_a\sum_{\substack{0\le i\le n\\S^i a\in\mathcal J_Y}}
    M_{n-i}(a) W_i(a) u(S^i a).
$$
No density threshold appears in this algorithm. The light part of the full marked sum costs $O_{\theta,A}((\ln Y)^{-A})$ by the same $H$ split as in §3, now retaining all dates. Equation (9) absorbs the unmarked heavy part, using the uniform bound on $B(Y,n)$. By (11) and (18) the remaining replacement costs $O_A(r^{-A})$. For each mark follow $2n$ odd steps, and read backward to find the next visits. These steps suffice even when the actual orbit never returns.

For (3) use (13) with $M_r$ in place of $m_*$. Maintain the latest visit and its weight along the first $n$ steps of each retained mark. This gives $\widehat A_r$ with the same error (17) by (6) and (18). The cost counts odd arithmetic steps, not bit operations on a constant-size machine word. For example, on a trajectory with $E_i$ total binary divisions at odd time $i$, the exact weight is $W_i(a)=3^i a/(2^{E_i}S^i a)$, where $E_i\le2i+\log_2 a$. Thus each individual term uses $O(n+r)$ bits apart from the representation of $Y$. Directed summation can avoid multiplying unrelated denominators.

## 7. Tests and context

[Exact code](shell_return.py) · [Data](shell_return.json) · [Return handoff](handoffs/shell-return.json) · [Entropy handoff](handoffs/shell-entropy.json)

Run `python -B inverse/shell_return.py --check`. The replay verifies (11)–(12) on 1,024 paths per additive rule $+1,-1,+5$. It compares direct finite marked sums with the last-visit identity using 2,048 odd sources below 4,096 and 32 clocks. At $Y=128$ it reduces 2,351 marked visits to 786 selected last visits before applying the heavy-entry condition. It separately uses the exact [trit table recurrence](harmonic-trace.md#6-tests-and-a-failed-stronger-inequality) through depth eight and encloses the entropy by reducing logarithms to $[1,2]$, then using the positive series for $2\operatorname{atanh}((z-1)/(z+1))$ with a geometric tail.

For the approximations in §6, the interval widths below include exact directed rounding of the rational **approximants only**.

| $r$ | $Y=n$ | Distinct mark sites | $\widehat A_r$ | $\widehat B_r$ |
|---:|---:|---:|---:|---:|
| 1 | 8 | 55 | $[.09456,.09458]$ | $[.13024,.13026]$ |
| 1 | 128 | 55 | $[.06171,.06172]$ | $[.06915,.06916]$ |
| 1 | 512 | 55 | $[.05640,.05641]$ | $[.05989,.05991]$ |
| 2 | 64 | 8,250 | $[.12534,.12535]$ | $[.15508,.15509]$ |

At $Y=n=8$ the actual $A,B$ are both zero for $\theta=1/2$. This is an immediate warning against using a fixed $r$ in (17). The tests also include small examples outside the stated range, marked separately in the data, to check nonempty heavy sets. For instance at $Y=82,n=7$ the site 121 maps to 91 in the same interval, giving the return price $1/7$.

The two altered additive rules retain return-gap telescoping. They fail other inputs as in [the three trit controls](harmonic-trace.md#6-tests-and-a-failed-stronger-inequality). The shift $-1$ expands weight on the fixed point of 1, and $+5$ gives a legal trit branch from the negative source $-1$ into 1. Planting an exit at 5 changes the fate of 7 without changing (1)–(3) for the original trit law.

**Precedents.** [Principia n-80477cea9b](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-80477cea9b) already relates a cycle-corrected limiting trace to large targets reached from a bounded set of origins. [Principia n-11bdcbd5b3 §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11bdcbd5b3) and [Weaver 176](https://rstation.ai/problems/collatz/papers/176) give the harmonic balance. The [earlier tilted test](../atg/late-trace.md) uses a different gap law and a range of columns and clocks. The present estimates use a single ordinary trit depth, a fixed multiplicative interval, and finite return prices to control the actual cap mass. The input on common clocks is [the argument from Tao's character estimate](../atg/tao-clock.md). Mali's local abstract query “Syracuse ternary density harmonic mass last visits to an interval occupancy escape flux Collatz first return shell” yielded no direct match for the finite return test. No priority claim or new Lean verification is made.
