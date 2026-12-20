# One unweighted family of smaller inputs

[Original weighted family](linear-anchors.md) · [Neighboring caps](cap-growth.md) · [Replay](isolated_probes.py) · [Data](isolated-probes.json) · [Handoff](handoffs/isolated-probes.json)

**Paper construction.** The two octaves of weighted reference clocks may be replaced in the limiting rank-one error by one unweighted list. The list may grow arbitrarily slowly. Its starts have prescribed consecutive odd departures and its corresponding caps are isolated leaf additions. This gives a smaller finite calculation. It does not yet show that the failure fraction on that list tends to zero.

## 1. The family and its price

Put $X=2^k$, $N=X/32$, $\gamma=\log_2 3$. Choose integers $m,\ell\ge1$ and $h=k-m-\ell$ satisfying

$$
 m\to\infty,\qquad h\ge1,\qquad k-m-\gamma\ell\to\infty .
$$

Write $M=2^m$. Use either of these prescription ranges.

* With [Tao's positive majorant](tao-clock.md), take $\ell\le C\log_2(2m)$ for any fixed $C$.
* With the [stronger clock manuscript](linear-anchors.md#2-the-external-input-and-what-it-actually-says), one may take $\ell\le\theta m$ for a fixed $\theta<(2-\gamma)/(2\gamma)=0.13092975\ldots$.

Use the following list, independent of all orbit labels,

$$
 \mathcal L_k=\{a:M<a\le2M,\quad a\equiv(-1)^\ell\bmod3\},\qquad
 p_a=2^\ell a-1,\quad v_a=3^\ell a-1,\quad y_a=2^h p_a .
$$

There are $M/3+O(1)$ tests. The caps satisfy $X<y_a<2X$ and $6\mid y_a$. The input $p_a$ is odd and a multiple of three. From $y_a/2$ go by $h-1$ halvings to $p_a$ and then by $\ell$ odd departures to $v_a$. This is an actual internal path at cap $y_a-1$ for all sufficiently large $k$, since $v_a\le2M3^\ell=o(X)$.

At these caps let $\Delta_y^D,\Delta_y^C$ denote the increments of the two graph energies in [the signed test](cap-growth.md#1-the-graph-and-the-target). Put

$$
 P_D(k)=\frac{\#\{a\in\mathcal L_k:\Delta_{y_a}^D>0\}}{|\mathcal L_k|},
 \qquad
 P_C(k)=\frac{\#\{a\in\mathcal L_k:\Delta_{y_a}^C>0\}}{|\mathcal L_k|}.
$$

At $y_a$ the old graph receives one new leaf, with no change to any old edge. Consequently the two indicators are exactly $1-b_{y_a-1}(p_a)$ and $1-c_{y_a-1}(p_a)$ respectively. No component sizes or graph sweep are needed to read their signs. One can instead use the **same cap** $L\ge3X$ for every $p_a$, in the two bit expressions, with no change to the limits below.

## 2. Error formulas

Use the [overlapping array and the coefficient $q_\lambda$](cap-profile.md#1-the-explicit-formula). The actual input matrix is approximated by $\mathbf J$ of rank 1, denominator exponent zero, and zero divisible error at all precisions. For every fixed $\lambda>1$ and $L=\lfloor\lambda X\rfloor$,

$$
 \boxed{\begin{aligned}
 \|H_X(c_L)-\mathbf J\|_F^2/(XN)&=q_\lambda P_C(k)+o(1),\\
 \|H_X(b_L)-\mathbf J\|_F^2/(XN)&=1-q_\lambda+q_\lambda P_D(k)+o(1).
 \end{aligned}} \tag{1}
$$

When $L/X\to\infty$ the formulas hold with coefficient 1. The formulas use a single list for both tests and the entire overlapping array. In particular one need not sum a distribution of hitting clocks, transfer the second octave separately or select a cap after learning a label.

There is also a match with [the Lean late-exit criterion](../research/late.md). Let $P_{k,L}(x)$ test survival through the first $k$ shortcut steps. Then for fixed $\lambda\ge3$,

$$
 \|H_X(b_L)-H_X(P_{k,L})\|_F^2/(XN)
       =q_\lambda P_D(k)+o(1). \tag{2}
$$

Indeed the squared error counts exits later than $k$. The term subtracted from the second line of (1) is exactly the mass of exits by $k$, which tends to $1-q_\lambda$. To verify the latter limit, fix $r$ first and count the first $r$ bits as in the profile proof. Between $r$ and $k$ the additive intercept is $o(X)$. On each column the $k$ fair bits are exact, and a crossing at $j$ requires a slope bounded below by a fixed positive constant. The bound $\mathbb E\sqrt{R_j}=\rho^j$, $\rho<1$, gives a tail $O_\lambda(\rho^r)$ after summing over $j\ge r$. Now let $r$ increase.

## 3. Proof of the list comparison

For any globally invariant $[0,1]$-valued function $g$ on positive integers, we have

$$
 \frac{1}{|\mathcal L_k|}\sum_{a\in\mathcal L_k}g(v_a)
 =
 \frac1Z\sum_{Z\le x<2Z}g(x)+O_A(m^{-A}),
 \qquad Z=M3^\ell . \tag{3}
$$

For a function only invariant on internal edges at a common cap $L'\ge X$, add $O(Z/L')$ to the error. All constants may depend on the fixed prescription parameters. We use this last statement only for sufficiently large $k$.

To see (3), write $a=3z+e$ with $e\in\{1,2\}$ fixed. The $z$ form a consecutive interval of length $M/3+O(1)$ with lower endpoint $M/3+O(1)$, and

$$
 v_a=3^{\ell+1}z+3^\ell e-1.
$$

Apply the two-reference comparison of [the cap profile, §2](cap-profile.md#2-density-and-finite-parity-information) to averages over this same interval of $z$ for any two offsets in $[0,3^{\ell+1})$. In the logarithmic range take $n=\lfloor m/10\rfloor$. In the linear range take $n=\lfloor\beta m\rfloor$ for

$$
 \gamma\theta/(2-\gamma)<\beta<1/2 .
$$

Stop after $n+1$ odd departures in both arms. The trit comparison costs $2E_{n,n+\ell+1}$ and is $O_A(m^{-A})$ by the chosen input. Fix $\xi>0$ sufficiently small that $2n<(1-2\xi)m$ eventually and retain clocks at most $(1-\xi)m$. The discarded geometric tail, the effect of rounding the low-bit distribution on the interval of $z$ and the cost of translating the remaining high quotient by a bounded integer are all exponentially small in $m$. The lift bounds in [the stopped comparison](linear-anchors.md#3-proof-by-two-stopped-words) use the relative size of the offset and remain uniform in $\ell$.

In the capped case, on each arm the starting point is below $3Z$, and the additive term through the retained steps is at most $(3/2)^m=o(Z)$. The mean-one slope martingale bounds an exit by $O(Z/L')$ plus the exponentially small rounding cost. Finally average over the second offset. This fills the asserted octave up to relative endpoint corrections $O(1/M)$. There is no union bound over the offsets.

Apply (3) to the true invariant indicators of $C$ and $D$. Their limiting means are $d_C,d_D$ by [the density proof](cap-profile.md#2-density-and-finite-parity-information). A finite-cap substitution on the list could change either indicator only if the path is bounded and exceeds that cap. Every cap used on the list is at least $X$. Dominate all substitutions by the **single** internally invariant label

$$
 h_X(x)=\mathbf1\{\text{the orbit is bounded and at some time exceeds }X\}.
$$

It vanishes eventually on every fixed initial interval. Applied on $[Z,2Z)$, [the stopped bound (7)](linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test) gives a mean tending to zero because $Z\to\infty$ and $Z/X\to0$. Use (3) with this label at common cap $X$ to get the same conclusion on the list. This proves $P_C(k)\to d_C$ and $P_D(k)\to d_D$. Substitution into [the exact linear-cap formula](cap-profile.md#1-the-explicit-formula) gives (1).

## 4. Cost and obstruction

For example take $m=\lfloor\log_2\log_2 k\rfloor$, $\ell=\lceil\log_2(2m)\rceil$ for sufficiently large $k$. This uses $O(\log\log X)$ labels with the public clock estimate. The number of labels alone does not measure their running time. For each probe one can stop at the first exit or repeat. The reciprocal packing argument in [§2 of the transfer calculation](cap-transfer.md#2-the-error-in-the-table-is-negligible) gives $O(X^\beta)$ steps for an absolute $\beta<1$ at the selected caps. Thus even an individual traversal for every test costs $o(X)$ total steps, with $O(\log X)$-bit arithmetic and storage for visited vertices. With a common cap $3X$ the [smaller common graph](cap-network.md) is another implementation.

A proof that $P_C$ or $P_D$ has lower limit zero would settle the matching official step via (1) and the positive predecessor theorem. The new calculation removes the weights and cuts the list size. It leaves its outcome unproved. A choice with $m$ bounded cannot be substituted, because (3) then has no growing source of free bits, and selecting only a fixed congruence of *all* those bits has the same problem. In particular a finite verification of the small inputs at a given $k$ does not establish the asymptotic claim.

## 5. Checks and prior work

Run `python atg/isolated_probes.py`. Each sign is read first by graph insertion and checked by a separate forward traversal. The [replay data](isolated-probes.json) also use cap $3X$ both on the list and on the full matrix. For the signed controls the odd branch has addend $d$, the list uses $p_a=2^\ell a-d$ with $a\equiv d(-1)^\ell\bmod3$, and a possible endpoint beyond $2X$ is discarded. At the plant, 5 becomes a fixed point counted as a nontrivial cycle.

For $k=16,m=8,\ell=4$ there are 85 tests, or 86 in the $+5$ control. Counts in parentheses use the common cap in place of the varying ones. The last two columns count matrix addresses with multiplicity out of $134\,217\,728$.

| Rule | Cycle signs | Exit signs | Cycle errors | Late exits |
| --- | ---: | ---: | ---: | ---: |
| $+1$ | 0 (0) | 24 (11) | 0 | 4457138 |
| Plant at 5 | 55 (68) | 24 (11) | 74102455 | 4457138 |
| $-1$ | 50 (58) | 21 (10) | 53723230 | 4195913 |
| $+5$ | 51 (60) | 24 (13) | 67384685 | 4711739 |

These small parameters leave $Z/X=81/256$. They check signs and counts, with substantial finite discrepancies. There is no numerical certificate of the small remainder in (1) at these scales.

[Principia n-a5f4deb78e](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a5f4deb78e) establishes the usefulness of **every fixed** progression by bounded actual inverse words and positive predecessor density. The list above uses a growing prescription, varies the caps, and measures both limiting errors. See [the earlier peak constructions](https://rstation.ai/problems/collatz/papers/395) for prescribed climbs. No smooth real density conditional on a fixed trit endpoint is needed. Such a premise would need to address [the singular conditional law studied here](https://rstation.ai/problems/collatz/papers/175).

Combined local searches via [Mali's literature tool](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) included *Collatz powers of two arithmetic progressions predecessor density*, *Collatz conditional real ternary fibre absolute continuity*, *conditional real law fixed trit target singular* and *inverse word absolute continuity normalized defect real*. The references in the proofs identify which inputs are used.
