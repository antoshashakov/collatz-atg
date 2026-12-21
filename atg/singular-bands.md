# A sharp obstruction for a signed pair at the last trit

**Boundedness, transfer test only.** Averaging over odd dates and total clocks improves the [finite signed upper](spectral-penalty.md) for diffuse tests. It does not give uniform cancellation on a single last-trit difference. Here the two signs can have exactly the same lower trits, and one can even fix the center at $-1$. The lower holds for mixtures of many different dates, up to the fixed-margin entropy threshold. The proof uses parity of the denominator of a rational lift. It does not assume anything about positive Collatz trajectories.

## 1. The test

Use the [odd trit transfer](trit-flux.md#1-the-upper-bound)
$$
 A h(y)=\sum_{e\ge1,\ 2^e y\equiv1\bmod3}
                  3\cdot 2^{-e}h\big((2^e y-1)/3\big).
$$
Let $Q=3^n$, $q=Q/3$, $\gamma=\log_2 3$ and
$$
 h_a=Q\left(\mathbf1_{x\equiv a\bmod Q}
                     -\mathbf1_{x\equiv a+q\bmod Q}\right).
$$
Here $a$ can be any integer, with $|a|\le2^{o(n)}$ along the sequence. This is a trit martingale difference of mean norm 2. The notation $\|\cdot\|_1$ uses normalized counting on any common period. For the fixed center $a=-1$, the two representatives $Q-1$ and $q-1$ are both even. Thus this particular difference has *zero* cost in the signed first block on odd inputs, independently of their labels. There is no claim that it is itself $Ag-g$ for a mean-one $g$.

Fix a band of odd dates $r$ between $l$ and $u$, with $l\to\infty$, $u=O(n)$ and
$$
                2u\le\gamma(n+l)-\epsilon n                      \tag{1}
$$
for a fixed $\epsilon>0$. Uniformly for real weights with $\sum_r|\lambda_r|=1$ on this band,
$$
 \boxed{\quad
       \left\|\sum_{r=l}^u\lambda_r A^r h_a\right\|_1
                   \ge \tfrac13-o(1) .
 \quad}                                                         \tag{2}
$$
For even $a$ the constant $1/3$ can be replaced by 1. The same construction gives the following two improvements.
* At one date in this range the norm is $2-o(1)$ for **every** indicated integer $a$.
* There are explicit dyadic rational centers $a=a_n$ interpreted in the trit ring for which the norm on the entire band is $2-o(1)$, even for signed weights with $\sum_r|\lambda_r|=1$. The positive entry can have an even representative and hence zero positive cost in the odd first block.

The interval formulation gives a uniform positive lower for any probability mixture on
$$
         l_n\le r\le\left(\frac{\gamma}{2-\gamma}-\eta\right)n,
               \quad l_n\to\infty,\quad \eta>0                    \tag{3}
$$
with a constant depending on $\eta$. Section 5 gives the details and the fixed-margin upper on the other side.

## 2. A trit collision forces equality over the rationals

For independent positive gaps of law $2^{-e}$, let $s_i$ denote their partial sums, $p=s_r$ and
$$
    V_r=\sum_{i=1}^r 3^{i-1}2^{-s_i},\qquad
    z=V_r+3^r2^{-p}a .
$$
Conditional on this word the positive distribution in $A^r h_a$ is uniform on the cylinder at $z$ of depth $n+r$. The negative distribution is uniform on the cylinder at
$$
           z+3^{n+r-1}2^{-p}
                    \pmod {3^{n+r}} .                            \tag{4}
$$
Each word has probability $2^{-p}$. To check the cylinder formula, push a uniform trit input of residue $a$ or $a+q$ through the affine maps $(3x+1)2^{-e}$ in reverse gap order. The free trits stay uniform after the prescribed $n+r$ digits. The one-gap push has density operator $A$.

Here and below an extra center $a=B/2^h$ with $h=o(n)$ and $|B|\le2^{o(n)}$ is allowed, and the integers use $h=0$. Retain words satisfying
$$
          p\le 2u+\epsilon n/4,\qquad
          V_r\le n^4,\qquad 3^r2^{-p}\le n^4 .
$$
The discarded probability is $o(1)$ uniformly in the band. Use the geometric clock variance $2r$ and the identities $\mathbb E V_r=r/3$, $\mathbb E(3^r2^{-p})=1$. Every retained real $|z|$ is $2^{o(n)}$, with denominator dividing $2^{p+h}$.

Two retained words, possibly from different dates, cannot have the same first $n+l-1$ trits of $z$ unless the two rational values of $z$ are **equal**. Indeed clear the denominators by $2^{h+\max(p,p')}$. The difference is an integer divisible by $3^{n+l-1}$ and of ordinary absolute value at most $2^{2u+\epsilon n/4+o(n)}<3^{n+l-1}$ by (1). This proves equality. Thus one can label each active bottom cylinder by its unique rational $z$, before looking at the final trit changes in (4).

At a single date the positive cylinders of retained words are now disjoint from the negative ones. Equal rational centers give the same positive cylinder, and the shift in (4) is nonzero. The contribution from discarded words has norm at most twice their probability. This proves the single-date assertion.

## 3. A denominator test across all dates

Let $d(z)$ be the exponent of two in the reduced denominator of $z$, with $d(0)=0$. In a bottom cylinder labeled by $z$, look at the first trit where the argument $y$ differs from $z$. If this is trit $n+r$ for some $l\le r\le u$, give $y$ the test value
$$
          (-1)^{d(z)}
          \chi\big((y-z)/3^{n+r-1}\bmod3\big),\qquad
          \chi(1)=1,\quad\chi(2)=-1.
$$
Use zero in all other cases. This defines a single bounded function on period $3^{n+u}$.

For any retained word the positive cylinder gives mean test value zero. All its trits after $n+r$ are still uniform, so any later first difference has equiprobable signs. The negative cylinder has first difference at $n+r$ and test value $(-1)^{p+d(z)}$, by (4). Multiplying the test on each first-difference level $n+r$ by $\operatorname{sgn}(\lambda_r)$ preserves the positive-cylinder cancellation. With these signs the test on the combined signed transfer is minus the mean of $(-1)^{p-d(z)}$, up to $o(1)$, with the mean taken over the original words at dates weighted by $|\lambda_r|$. This comparison applies separately to every date using the same test.

We evaluate that expectation for an integer $a$. Starting from $a$ apply the affine rules $x/2$ for a zero and $(3x+1)/2$ for a one, with the bits prescribed even if they disagree with the current parity. For each gap in reverse order use a one followed by $e-1$ zeroes. The resulting rational value is $z$. The first bit is one and the next $r-1$ bits are independent fair bits, since the independent geometric gaps may be generated by an infinite sequence of fair bits after the first one. There are always at least $r$ bits before truncation.

As long as the prescribed bits agree with the actual parity the states are integers. At the first disagreement the denominator becomes two. Thereafter **every** bit doubles the reduced denominator, because for odd $b$ and $j\ge1$ both $b$ and $3b+2^j$ are odd. If $J$ is the number of agreeing initial bits before the first mismatch, or $p$ when all agree, then
$$
                          p-d(z)=J.
$$
For even $a$, $J=0$. For odd $a$, $\Pr(J=j)=2^{-j}$ for $1\le j<r$, and the remaining mass is $2^{1-r}$. Therefore uniformly in odd $a$,
$$
       \mathbb E(-1)^J=\sum_{j\ge1}(-1)^j2^{-j}+O(2^{-r})
                         =-\tfrac13+O(2^{-r}).
$$
This proves (2) by the bounded test, including for repeated rational centers occurring at different dates.

## 4. Centers that separate the dates exactly

Choose $h\ge3$ with $2^{h-2}>u$, for example $h=\lceil\log_2(u+1)\rceil+2$ for $u\ge1$. For the dyadic center $a=-B/2^h$ take $B$ the least positive representative of $Q$ modulo $2^{h+1}$. Its trit representative is $(Q-B)/2^h$, an even positive integer for large $n$. The numerator
$$
                    -3^r B +2^h(2^p V_r)
$$
of $z$ over $2^{h+p}$ is odd. Thus equal rational $z$ forces the same clock $p$, then the same $3^r\bmod 2^h$. The order of 3 modulo $2^h$ is $2^{h-2}$. Indeed $v_2(3^{2^j}-1)=j+2$ for $j\ge1$ by successive squaring, and the order is a power of two. It follows that the dates coincide. All retained signed measures for distinct dates are disjoint, and within one date the positive and negative measures are disjoint. This proves the asserted norm $2-o(1)$.

## 5. The fixed-ratio threshold

Partition the range (3) into $O_\eta(1)$ bands of width at most $(2-\gamma)\eta n/4$. At upper endpoint $u$ the slack $\gamma(n+u)-2u$ is at least $(2-\gamma)\eta n$. Moving from $u$ to the lower endpoint $l$ in the right side loses at most $\gamma(u-l)$, leaving (1) with a fixed positive margin. Choose a band carrying a positive fraction of the total absolute weight.

Each $A^r h_a$ is a difference at exact trit depth $n+r$ because of (4). With $P_d$ denoting conditional averaging to depth $d$, the difference $P_{n+u}-P_{n+l-1}$ isolates the chosen band. Its mean-norm operator bound is 2. Thus (2) gives a positive lower on the full mixture in (3), even allowing signed weights with normalized absolute sum.

In the opposite direction there is an external paper input. The [fixed-margin estimate in the trit and clock comparison](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-3682918bba#n-3682918bba), [Theorem 1](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=1), implies
$$
 \sup_a\|A^r h_a\|_1\ll_{\eta,D} r^{-D}
 \quad\text{for }\quad
     r\ge\left(\frac{\gamma}{2-\gamma}+\eta\right)n
 \quad (D>0).
$$
Indeed $\gamma(n+r)\le(2-\delta)r$ for a fixed $\delta>0$. Replace the $n$ trits above the bottom $r$ of $V_r$ by independent uniforms while keeping $p$. Both centers then give the same law, as translation by $3^r2^{-p}a$ or by $3^r2^{-p}(a+q)$ only acts on the uniform part. The triangle inequality gives the assertion. That source already establishes the entropy threshold for replacement and the lack of such replacement on the other side. The argument above gives an obstruction for a *specified pair of translates*, including convex or signed mixing over dates. The next section treats the central-limit window from below.

## 6. A one-sided estimate inside the transition window

Let $\Phi$ be the standard normal distribution function. Allow integer centers $|a|\le n^2$ or the dyadic centers of §4. Take $l\sim \gamma n/(2-\gamma)$, $u-l=o(\sqrt n)$ and
$$
        \frac{\gamma(n+l)-2l}{\sqrt{2l}}\longrightarrow t\in\mathbb R.
$$
For every signed mixture as before the lower in (2) becomes $\Phi(t)/3-o(1)$, improved to $\Phi(t)-o(1)$ for even $a$. A single date or the dyadic choice gives **$2\Phi(t)-o(1)$**. This is a lower bound only.

In §2 retain clocks $p\le p_0$ where $p_j=\lfloor\gamma(n+l)-(30-10j)\log_2 n\rfloor$ for $j=0,1$. The same estimates on $V_r$ and $3^r2^{-p}$ apply. The collision argument remains valid since $|z|\le n^4(1+n^2)$ and $2^h=O(n)$ for the centers considered. The central limit theorem for sums of geometric gaps gives retained probability $\Phi(t)+o(1)$ and probability $o(1)$ for $p_0<p\le p_1$, uniformly on the band. Indeed the normalized thresholds converge to $t$ along every sequence of dates in the band. In §3 the joint expectation of $(-1)^J$ times the retention indicator is $\Phi(t)$ times the earlier limiting expectation, up to $o(1)$. To see this, condition first on a fixed number $m$ of initial gaps in the bit order. The event $J=j<m$ is then decided, and the remaining clock obeys the same central limit theorem at every fixed value of the initial gaps. Use bounded convergence, then send $m$ to infinity using the geometric bound on $J$.

It remains to protect the retained test from the discarded mass, which can now be of constant order. Support the test only on the bottom cylinders labeled by retained words. This also works for the sign test on disjoint cylinders used at one date and in §4. There are at most $(u-l+1)2^{p_0+1}$ occupied bottom cylinders. Indeed at date $r$ and clock $p$ there are at most $2^p$ words. For any fixed $r,p$ the integers
$$
            P=2^p V_r=\sum_{i=1}^r3^{i-1}2^{p-s_i}
$$
are distinct. For $r\ge2$, subtract $3^{r-1}$ and take the binary valuation to recover the last gap. Divide by its power of two, repeat, and recover the first gap by the clock. A prescribed bottom cylinder fixes $P\bmod 3^{n+l-1}$ once $a,r,p$ are fixed, including for the negative sibling. With $V_r\le n^4$ the total probability at that clock in this cylinder is therefore at most
$$
                2^{-p}+n^4\,3^{-(n+l-1)}.
$$
Sum this estimate over all occupied cylinders and $p_1<p\le 4u$ to get $o(1)$ uniformly for each $r$. The clock above $4u$ and the event $V_r>n^4$ have probability $o(1)$ as before. Thus all discarded mass together changes the retained test by $o(1)$, proving the lower. The fixed-margin upper from §5 is not used here.

## 7. Replays and application to the upper

[Exact cylinder verifier](singular_bands.py) · [Data](singular-bands.json) · [Handoff](handoffs/singular-bands.json)

The verifier takes $n=18$, dates 2 through 5 and coefficients $(-1)^r/4$, keeping clocks through 15. It constructs the signed values on common trit cylinders and checks the rational identifications and the test in §3. It also recovers the original gaps from the numerator by successive valuations and checks the denominator rule against a direct parity replay. For center $-1$ it encounters 1,086 rational centers present at multiple dates. The full signed norm is at least $2681161/1769472>1.51$ after deducting twice the omitted probability. For $-9/32$ there are no shared rational centers across the dates. The tests illustrate the finite argument only.

Mali's local combined searches used *Syracuse conditional mixing fixed trit translates* and *Collatz denominator parity dyadic inverse clocks*. See [the joint clock and trit paper](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-3682918bba#n-3682918bba) for the entropy threshold and [the earlier Fourier work](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-6c8ada1e30#n-6c8ada1e30) for a more restricted range. The denominator used above concerns affine images of a **specified signed pair**. Its parity argument alone also works with an odd additive term other than 1, since the first parity mismatch still creates a denominator two. The [finite-cap arithmetic identity](finite-flux.md#7-checks-and-related-work) is where the specific inverse branches must match the actual rule.

For the [signed upper](spectral-penalty.md), estimating every transported test against an arbitrary bounded terminal value by its mean absolute norm cannot work uniformly on these pairs before the threshold. The test of §3 can depend on the entire arithmetic cylinder. There is no reason for it to agree with a true first-exit weight. The result places **no lower bound** on the actual signed error. The required upper remains a vanishing bound on the full signed first term plus the tail for a feasible trial. The same normalized squared late error, integral rank-$N/16$ approximation with zero denominator and divisible-error exponents, and [formal implication](../research/late.md) still apply.
