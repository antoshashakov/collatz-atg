# A finite upper for late exits from short arithmetic tests

[Late-error criterion](../research/late.md) · [Odd inverse trace](../inverse/trace-rank.md) · [Exact controls](late_trace.py) · [Data](late-trace.json) · [Trace handoff](handoffs/late-trace.json) · [Numerator handoff](handoffs/numerator-screen.json)

**Boundedness only.** We bound the actual late-exit error by a test on the positive representatives of the tilted trit distribution. It suffices to make the test small on a sparse choice of depths. The construction eliminates a superpolynomial factor at the fastest end, omits all small representatives and removes a class of words with short integer decompositions. The uniform estimate on the remaining positive representatives is open.

## 1. The finite test

Write $T(2x)=x$, $T(2x+1)=3x+2$, $U(x)=(3x+1)/2^{e(x)}$ on positive odd $x$, where $e(x)=v_2(3x+1)$. Use base-two logs and put $a=\log 3$, $b=\log(3/2)$. Take $X=2^k$, $N=X/32$, $L\ge3X$, and

$$
 D=\lfloor k/3\rfloor,\qquad M=\lfloor D^B\rfloor,\qquad B>0\text{ fixed}.
$$

For $D\le n\le 2D$, take independent gaps $E_i$ with $\Pr(E_i=e)=3/4^e$ for $e\ge1$, and write $s_i=E_1+\cdots+E_i$. As in [the inverse trace, (1)](../inverse/trace-rank.md#1-objects-and-motivation), define

$$
 z_n(y)=\frac{3^n}{y^2}\Pr\left\{
    \sum_{i=1}^n3^{i-1}2^{-s_i}\equiv y\pmod{3^n}
                                  \right\}
 \qquad(y\text{ positive odd}).
$$

There is an absolute $c>0$ such that one may use the following range of columns for all sufficiently large $D$,

$$
 \mathcal I_n=\{y\text{ positive odd}:D^{1.01}<y\le
            (3/2)^n 2^{-c(\log n)\log\log n}\}.                 \tag{1}
$$

Here and below, a smaller positive $c$ is harmless. For an implementation with no unknown constant, one can instead use $(3/2)^n/n^A$ for **any fixed $A>0$**, with onset depending on it. For large $D$ the upper endpoint is below the modulus. No negative representatives are used.

Let $u_n=\max_{y\in\mathcal I_n}z_n(y)$ with empty maximum zero. Let $U_D$ be the $\lceil D^{0.99}\rceil$-th smallest $u_n$ over the indicated depths. Thus proving a small upper on **any** $\lceil D^{0.99}\rceil$ chosen depths suffices.

For $\tau_L(x)=\inf\{i:T^i x>L\}$ with the convention $\inf\varnothing=\infty$, let $b_L$ indicate no exit, $P_{k,L}$ indicate $\tau_L>k$ and $H_X(f)=(f(i+j))_{X\le i<2X,\ 0\le j<N}$. For every fixed $A'>0$,

$$
 \boxed{\quad
 \frac{\|H_X(b_L)-H_X(P_{k,L})\|_F^2}{XN}
 \ll_{B,A'}(\log M)^{-A'}+\min(1,M^2 U_D).
 \quad}                                                         \tag{2}
$$

The proof in fact yields the same estimate for **any** $M\to\infty$ bounded by $D^B$, with the same column range. If $U_D$ tends to zero along any unbounded sequence, choose $M\le D$ tending to infinity with $M^2U_D\to0$ there, e.g. the integer part of $\min(D,U_D^{-1/4})$. Taking $k=3D$ and $L=3X$, [the Lean late-exit criterion](../research/late.md#1-why-the-premise-suffices) would give **noDivergentOrbit**. The [rank-$N/16$ integral prefix approximation](../research/late.md#2-an-actual-integral-approximation) has zero denominator exponent and zero divisible error at all precisions. Its squared residual divided by $XN$ satisfies (2) with a changed constant and an additional $O(N^{-\gamma})$, $\gamma=1-H_2(1/a)>0$.

## 2. Passage to small starts

For $g=1-b_L$ and $w\in\mathbb R$ write $F_g(w)$ for the mean on the integer octave $[2^w,2^{w+1})$. For $r=\lfloor k/4\rfloor$, any address with $k<\tau_L<\infty$ has $g(T^r x)=1$. An integer occurs at most $N$ times. Bound by the sum on the two complete octaves $[X,2X)$ and $[2X,4X)$ divided by $X$.

Use the [delayed comparison, (4), with the positive integral (2)](../rigidity/cap-flux.md#2-changing-the-cap-at-a-delayed-date), taking the reference argument down to $v=\log M$ by its equation (2). We obtain

$$
 \frac{\|H_X(b_L)-H_X(P_{k,L})\|_F^2}{XN}
 \ll_{B,A'} \sup_{v-1\le w\le v} F_g(w) + v^{-A'} .                \tag{3}
$$

For clarity the larger octave has the same delay $r$ and cap $L$, with $L/(2X)\ge3/2$. In the proof of that comparison, shortening $r$ to $r_0=\lceil C\log k\rceil$ costs $O_{A'}(k^{-A'})$ by the union of the binomial upper tails on $[r_0,r]$. At each retained word with at most $0.55r_0$ odd inputs the terminal scale is at most $2X\cdot 2^{-(1-0.55a)r_0}$. Its trit progression compares to the corresponding full octave by [the two-reference proof](isolated-probes.md#3-proof-of-the-list-comparison), with the same negligible error by choosing $C$ large. One may now apply [the stopped comparison (7)](linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test) directly down to $v$ on both octaves, also proving (3). These are paper deductions from [Tao's estimate](tao-clock.md).

If the supremum in (3) is nonzero there is a positive odd $x\le2M$ with finite exit. Indeed all initial halvings of a start in that interval are internal. The rest of the proof detects **one such start**. No assumption about the relative frequency of its low binary or ternary digits is made.

## 3. Which representatives can matter?

Let $x$ be such a start. Up to $2D$ odd steps, even the largest intermediate shortcut value plus one is at most $(3/2)^{2D}(2M+1)=o(X)$. Thus the path remains inside the cap through these steps. No repeat can occur there because a repeated state before the first exit would prevent any exit. Put $y_n=U^n x$. The exact contribution of this individual path is

$$
 z_n(y_n)\ge x^{-2}
       \prod_{i=0}^{n-1}\left(\frac{3U^ix}{3U^ix+1}\right)^2
       \ge c_0 x^{-2}                                             \tag{4}
$$

for an absolute $c_0>0$. The first bound reads the gaps in reverse order, as in [the inverse formula](../inverse/trace-rank.md#1-objects-and-motivation). The second uses the uniform summability of reciprocals on distinct segments proved [there in §2](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path). Indeed the sum of $1/U^i x$ is uniformly bounded, and $\log_e(1+1/(3u))\le1/(3u)$.

**Small columns.** By that same elementary packing argument the number of dates with $y_n\le D^{1.01}$ is $O(D^{1.01\beta})$ for $\beta=\max(H_2(3/5),3a/5,b)<0.972$. This is $o(D^{0.99})$. More generally one may use any lower cutoff $D^\kappa$ and order statistic $\lceil D^\alpha\rceil$ with $\kappa H_2(1/a)<\alpha\le1$. For this refinement let $P(R)$ be the supremum of the number of distinct visits through $R$ over all distinct segments. For $1/2<p<1/a$, with $R=2^j$, the same proof keeps the distinct shifted images in the count,

$$
 P(R)\le j+R^{H_2(p)}+P(3^{pj}+(3/2)^j).
$$

For each $\beta>H_2(1/a)$ choose $p$ close enough to $1/a$ that $H_2(p)<\beta$. Round the argument of the last term up to a power of two. It is eventually at most $R^\xi$ for some $\xi<1$. Induction now gives $P(R)\ll_\beta R^\beta$. This is the elementary prefix version of the trajectory sparsity estimates discussed in [rStation 175, §1](https://rstation.ai/problems/collatz/papers/175).

With [the mixed Fourier manuscript, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1), one may instead take $\kappa\cdot0.93084<\alpha\le1$. Indeed for $R=2^j$ discard the last $\lfloor5j/3\rfloor$ dates. Except for $O(R^{0.93084+0.989\eta})$ starts in $[1,R]$, some image within that many steps falls below $R^{1-\eta}$, by the actual-size test with $w=\eta j$. Each image on a distinct segment can be charged at most $1+\lfloor5j/3\rfloor$ times. Thus $P(R)\ll R^{0.93084+0.989\eta}+j P(R^{1-\eta})+j$. Taking $\eta>0$ sufficiently small for the chosen exponent and repeating the induction proves the claim.

**Large columns.** A rise in the odd map has $e=1$. Its effect on state plus one is multiplication by $3/2$. Any other step has $e\ge2$ and does not increase state plus one. If $P$ of the $n$ steps are rises, then

$$
 y_n+1\le (x+1)(3/2)^P .
$$

If $P\le n/2$ this is already considerably better than (1). Otherwise the ratio $P/(1+\log(x+1))$ is at least a constant times $n/\log n$ since $x\le 2D^B$. By [Weaver, rStation 174, Theorem 1](https://rstation.ai/problems/collatz/papers/174), the number of maximal groups of rises is at least $c_1(\log n)\log\log n$. Each two successive groups require a separating nonrise. Thus $n-P\ge c_1(\log n)\log\log n-1$, and after absorbing the polynomial $x+1$ this proves the upper endpoint of (1). We treat the quantitative result as a manuscript input. The weaker endpoint with $n^{-A}$ follows independently from §4.

Select the $\lceil D^{0.99}\rceil$ smallest maxima. At least one of those depths has $y_n\in\mathcal I_n$. Hence $U_D\ge c_0/(4M^2)$ whenever the supremum in (3) is nonzero. This proves (2).

Conversely if all trajectories are bounded, $\sum_{y\ \mathrm{odd}}z_n(y)\to0$ by [the positive expansion](../inverse/trace-rank.md#1-objects-and-motivation) and dominated convergence over the starts $x$, since repeated odd states force the product in (4) to tend to zero. Thus asking for $U_D$ small retains the actual arithmetic difficulty. The upper (2) is a way of using a **finite one-sided estimate** on the indicated columns, including with a nonzero threshold if the low inputs through $2M$ are the target.

## 4. A short proof for the polynomial endpoint

This proof is included to separate the inputs. It gives the weaker endpoint using the classical Subspace Theorem alone. [Weaver, Theorem 2](https://rstation.ai/problems/collatz/papers/174) also gives the fixed-group implication below, and Theorem 1 there is stronger for counting groups. The [post-Mersenne estimate of Hart](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-33e39fb8ca) concerns a different range, with length proportional to the starting log height after an initial climb.

Given any fixed $r$ and $\epsilon>0$, a shortcut segment from a positive $x$ with at most $r$ even departures has length
$$
 t\le (1+\epsilon)\log(x+1)+O_{r,\epsilon}(1).                       \tag{5}
$$

Indeed put $v=x+1$. On an odd departure $v$ goes to $3v/2$, and on an even one to $(v+1)/2$. With $d\le r$ even dates $0\le j_1<\cdots<j_d<t$,
$$
 2^t(T^t x+1)=3^{t-d}v+\sum_{i=1}^d 2^{j_i}3^{t-d-j_i+i-1}.         \tag{6}
$$
Every summand is positive. All summands after the first have only primes 2 and 3. Apply [Evertse, Theorem 2, (14), p. 228](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf#page=5) with places $\infty,2,3$ and test place 2. In the formula, the product of the local absolute values of all summands is the part of $v$ prime to six. The maximum at 2 is at least $2^{-v_2(v)}$ and the absolute value of the sum at 2 is at most $2^{-t}$. The largest real coordinate is at most $3^t v$, by the shortcut growth bound. For every $\delta>0$ the theorem therefore gives
$$
 t\le \log v+\delta(t\log 3+\log v)+O_{r,\delta}(1).
$$
Taking $\delta$ small gives (5). The case $d=0$ follows just from $2^t\mid v$.

For completeness, divide a segment of $T$ into consecutive blocks ending at each $r$-th even departure and a possible shorter last block. If $z$ is the elapsed time at the start of a block, (5) bounds the new elapsed time by
$$
 (1+2b)z+2\log(x+1)+C_r
$$
using $\epsilon=1$. After $d$ even departures the number of blocks is at most $1+d/r$. Thus for any segment
$$
 t\le C'_r(1+\log(x+1))(1+2b)^{1+d/r}.                            \tag{7}
$$
Take the segment ending at $U^n x$. Then $t\ge n$ and $d=\sum_{i<n}(e(U^i x)-1)$. On an even departure the ratio of the new state plus one to the old state plus one is at most $2/3$, because the smallest positive even state is 2. Consequently
$$
 U^n x+1\le(x+1)(3/2)^n(2/3)^d .
$$
For $x\le2D^B$, (7) implies $d/\log n\to\infty$ uniformly as we may choose $r$ arbitrarily large before taking $D\to\infty$. This proves the version of (1) with any prescribed polynomial saving. The same argument works, with the prefactor $x+1$ retained, if $\log(x+1)\le n^{1-\eta}$ for fixed $\eta>0$.

One consequence for an **individual** cap clock is worth quantifying. If $x\le k^B$ has finite first exit from $[1,3\cdot2^k]$, its time is greater than
$$
 k/b+A\log k
$$
for every fixed $A$ once $k$ is sufficiently large. With the stronger external group estimate, $A\log k$ can be replaced by $c_2(\log k)\log\log k$ for some $c_2>0$. Indeed an exit must be at an odd departure. In a shortcut word of length $t\asymp k$ having enough growth to exit, either at least $t/4$ departures are even, or the completed odd steps contain at least $t/2-1$ rises. Each nonrise separating the rise groups contributes an even departure. Use (7), or the group estimate, and the elementary bound $T^t x+1\le(x+1)(3/2)^t 2^{-d}$. Removing initial halvings only reduces the log height. The longer clocks are automatic. The new term is smaller than the $\sqrt k$ fluctuation on the incoming passage from heights near $2^k$. This alone cannot extend that average clock estimate by a fixed multiple of $k$.

## 5. Removing words in the intermediate range

There is an additional restriction on the words counted by the surviving columns. This restriction is expressed directly in terms of the word, its endpoint and ordinary integer arithmetic. It can be used simultaneously with (1). It covers arbitrary sums of a bounded number of positive integers with small factors outside a fixed prime set, whether or not the word is periodic.

For a positive integer $b'$ and a finite set $S$ of primes containing $2,3$, let $[b']_S$ be the largest divisor with primes in $S$ and write
$$
 h_S(b')=\log(b'/[b']_S).
$$
For an integer $J\ge1$ set
$$
 C_{S,J}(B')=\min_{1\le j\le J,\ b_i\ge1,\ \sum b_i=B'}
             \sum_{i=1}^j h_S(b_i).
$$
Use $C_{S,J}(0)=0$. Write $P=S\setminus\{2,3\}$.

Read the given gaps in **forward** order $E_n,\ldots,E_1$. Each gap $e$ contributes an odd departure followed by $e-1$ even ones. The resulting word $\omega$ has length $t=s_n$. Let $a_j$ be the number of ones in its first $j$ bits, including $a_0=0$. For integers $0\le r\le q$, $q\ge1$ put
$$
 B_{q,r}(\omega)=\sum_{j=0}^{t-1} c_{\omega_j}2^j3^{n-a_{j+1}},
 \qquad c_0=r,\quad c_1=q-r .
$$
Thus $B_{1,0}$ uses only the ones, $B_{1,1}$ uses only the zeroes and $B_{2,1}$ uses every departure. Along a physical path from $x$ to $y$ the shifted state $qz+r$ obeys
$$
 2^t(qy+r)=3^n(qx+r)+B_{q,r}(\omega).                               \tag{8}
$$

Fix $S,J$ as above and $0<\epsilon<1$. In $z_n(y)$ retain only the words satisfying both
$$
 \begin{aligned}
  n\le t &\le a n+(\log n)^2,\\
 C_{S,J}(B_{q,r})+\log q
    &\ge (1-\epsilon)t+\log [qy+r]_P
    \quad\text{for all } 0\le r\le q\le 2^t,\ q\ge1 .
 \end{aligned}                                                     \tag{9}
$$
One can use any subfamily of shifts instead, or any finite menu of decompositions in place of the minimum. The maximum over columns and then the order statistic are taken on these **reduced** sums. Inequality (2) still holds, with onset and constants also allowed to depend on $S,J,\epsilon$.

**Proof.** Only the individual terms used in (4) have to be retained. Their total clock satisfies
$$
 2^t y=3^n x\prod_{i<n}(1+1/(3U^i x))\ll3^n x
$$
by distinctness, so the first test follows from $x\le2D^B$. For the second, apply [Evertse (14)](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf#page=5) to the list $3^n(qx+r), b_1,\ldots,b_j$ for **any** permitted decomposition in (8), using places $S\cup\{\infty\}$ and testing $P\cup\{2\}$. For $B_{q,r}=0$ use the first coordinate alone. All terms are positive, so no nonempty subsum vanishes.

* The product of the local absolute values of all entries is $2^{h_S(qx+r)+\sum h_S(b_i)}$.
* The additional product for their sum at the test places is at most $2^{-t}/[qy+r]_P$.
* The product of the maxima there is at least $1/[qx+r]_{P\cup\{2\}}$, by the first coordinate. At the real place the maximum is at most $2^t(qy+r)$, of log height $O(t)$ uniformly even when $q$ varies in the given range.

The inequality therefore gives, for every fixed $\delta>0$,
$$
 t+\log[qy+r]_P
 \le \log(qx+r)+\sum h_S(b_i)+\delta O(t)+O_{\delta,J,S}(1).
$$
The first term on the right is at most $\log q+O_B(\log n)$. Choose $\delta$ sufficiently small and take $D$ large. This proves (9) **uniformly in the shifted coordinate**, since the theorem sees only positive integers, a bounded number of summands and one fixed prime set. There is no union bound over the possible integer values. The branch formula (8) is the reason that varying $q$ costs one $\log q$ in (9). A high divisibility estimate for the shifted output alone that neglects this cost would be invalid.

One application of this restriction uses the **sum over all odd inputs**, with $q=1,r=0$. Partition those inputs into at most $J$ sets, in any order, and write $B_i$ for their positive contributions. For a distinct prefix starting at $x\le 2D^B$ with $t=a n+o(n)$, we have $B_{1,0}\ll3^n x$ and
$$
 \sum_i\log(B_i/[B_i]_S)\ge a n-o(n).
$$
The little-oh follows by applying (9) for each fixed $\epsilon$. Even at this nearly neutral slope, any partition or **other positive decomposition** with a fixed proportional saving below $a n$ is ruled out. This is a restriction on integer numerators. It does not follow just from the number of words of the given odd count.

**Limit of the argument.** A candidate upper for the arithmetic test would be a positive decomposition with $C_{S,J}(B_{q,r})+\log q<t+\log[qy+r]_P-\epsilon t$ for every word capable of carrying sufficiently much column mass, outside a collection whose contribution to that column is $o(1)$. No construction giving this saving for the remaining words is known here. The $\binom{t}{n}$ possible parity sets can have fewer than $2^t$ members by an exponential factor while their integer numerators still require the full height. A decomposition into a number of summands growing with $t$ is outside the proof. Allowing a negative summand also requires a separate check of vanishing subsums.

For context [rStation 15, Theorem 9](https://rstation.ai/problems/collatz/papers/15) treats adaptive periodic words in rational dynamics, and [rStation 174, Theorems 2–5](https://rstation.ai/problems/collatz/papers/174) gives stronger quantitative counts for prescribed rises and falls. Equation (9) addresses arbitrary positive integer decompositions of the shifted numerator, with an explicit simultaneous charge for the primes of the endpoint. Its Diophantine inequality is the classical theorem cited above.

**Sharper charge.** The proof actually pays $\log((qx+r)/[qx+r]_{\{3\}})$ in place of $\log(qx+r)$. Thus one can sharpen (9) further by **subtracting** $v_3(qx+r)\log 3$ from the left side of its second line. For a legal inverse word the factor $qx+r$ is recovered directly as $(2^t(qy+r)-B_{q,r})/3^n$. This can be useful if $q$ is large and the shifted input is highly divisible by 3. It does not make an arbitrary adaptive shift free.

## 6. Exact replay and failure conditions

Run `python atg/late_trace.py`. The [integer replay](late-trace.json) evaluates the entire unfiltered law at $n=5$ by summing a geometric series over each first-gap class modulo $2\cdot3^{n-1}$. It independently enumerates 3,003 ordered gap words with $t\le15$, takes the **odd** lift in $[1,2\cdot3^n)$ and reverses every step. It checks (4)'s individual weight formula, (6), (8), and domination of each partial column by its full value. On these partial words it uses $S=\{2,3,5\},J=1,\epsilon=1/10$ in the second line of (9), with the following menus. The large-column cutoff and the asymptotic constants in (2) are not tested here.

| Shifts | Occupied trit classes | Largest partial $z_n$ on the odd lifts |
| --- | ---: | ---: |
| None | 162 | $107055837/1073741824$ |
| $r/q=0,\ q=1$ | 87 | $81900963/1073741824$ |
| $q=1$, both choices | 35 | $65603439/1073741824$ |
| All $q\le4$ | 12 | $59049/536870912$ |

Small examples **can fail** all the asymptotic restrictions. On the positive rule only 73 out of 384 trajectories from the 128 odd origins through 255, read at $n=4,8,12$, pass the four-denominator menu. This illustrates the unknown onset of the Diophantine estimate. Applying the menu as a certificate of impossibility at these finite depths would be unsound.

At $k=12,L=3X$ the late matrix counts in the four controls are $19364,19364,32749,37843$ respectively for the genuine rule, a fixed point planted at 5, the odd addend $-1$ and the odd addend $+5$. The script checks the signed branch identities up to any planted interruption. For addend $-1$ the fixed point $1$ gives an all-rise word at every length. Positivity in (6) would be lost for the corresponding change of coordinates. A fixed plant at 5 only changes a bounded tail in this test. Neither a planted bounded component nor a nontrivial cycle is an escaping seed.

The [planted escape](../research/exit-block.md#4-arithmetic-controls) starting at 5 gives $313723$ and $78494057$ late cells at $k=12,16$ respectively, confirmed by a separate replay. Taking the largest odd successor allowed by the standard growth bound gives $y_{n+1}\ge (3y_n-1)/2$, so $y_n\ge1+4(3/2)^n$ at every date. Thus the fast endpoint restriction in (1) would remove the very path to be detected in this model. The genuine identity (8) fails already at $5\mapsto7$.

The research search used [Mali's literature tool](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) with *Collatz odd runs Subspace theorem*, *Collatz parity words bounded runs finite power concatenation*, *Collatz S-unit numerator factor parity descent*, *Collatz pressure square applied trace inverse weighted trits* and *Collatz upper exponential growth divergent orbit odd density*. The audit also consulted *Collatz divergent orbit entropy Hausdorff dimension*, *Collatz divergent orbit real sum rationality offset*, *Offsets along one orbit*, *Collatz simultaneous merger affine synchronization*, *Collatz trit bias harmonic discrepancy odd roots*, *Collatz ternary cellular automaton boundary* and *Collatz escaping orbit clock cocycle height merger*. These local searches and the finite replays do not establish a uniform bound for the intermediate columns.

## 7. Quantitative version at the lower cutoff

Write $\mathcal E_{k,L}$ for the left side of (2). Under [Hou, (1)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72) one can replace $(\log M)^{-A'}$ in (2) by $M^{-\delta}$ for **every** $\delta<1-H_2(1/a)$. Under [the mixed Fourier manuscript, Theorem 1 and Lemma 4, pp. 1 and 9, including the cited landing inputs](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=9), one can take $\delta=0.0691$. In particular, on either set of inputs we obtain
$$
 \mathcal E_{k,L}\ll_{B,\delta} D^{-B\delta}+U_D^{\delta/2}.        \tag{10}
$$
This uses the strict threshold following (4). Choose $M$ to be a sufficiently small constant times $\min(D^B,U_D^{-1/2})$, rounded down to a power of two. If that number is bounded by the required lower threshold, the second term in (10) bounds 1 up to a constant. Otherwise no origin through $2M$ exits.

**Passage with no late crossing before $M$.** Work on both full source octaves separately. In the first $k$ steps the $k$ parity bits are uniform on either octave. The $k$-th state is at most $4\cdot3^{0.55k}+(3/2)^k$ outside a set of exponentially small fraction, by a binomial bound. Thus first entry through $R_0=2^{\lfloor0.9k\rfloor}$ occurs by time $k$ outside that set. A late address has no exit through time $k$.

At every dyadic $R$ from $R_0$ down to $2M$ inclusive, consider the **first** entrance through $R$, whose landing $y$ belongs to $(R/2,R]$. Mark $y$ if in its next $j=\log R$ steps it either fails to reach $R/2$ or goes above $L$. There are at most
$$
 O_\eta\big(R^{1-\gamma+\eta}+R^2/L\big)
$$
marked sites, for each $\eta>0$, where $\gamma=1-H_2(1/a)$. Indeed take $p<1/a$ sufficiently close to $1/a$. The terminal slope sends $y$ below $R/2$ if there are at most $pj$ odd inputs, for all sufficiently large $R$, including the additive term $\le(3/2)^j$. The upper crossing count is bounded by the mean-one slope martingale through $j$ with threshold $(L-(3/2)^j)/R$, using the whole period $1,\ldots,R$.

Use Hou's estimate (1) at each level with this marked set. It counts the original starts, with no assumption that a landing is uniform. Since $R/L\ll R^{-1/9}$, choosing the two exponent losses sufficiently small and summing the geometric bounds gives total $O_\delta(M^{-\delta})$. A successful first landing at $R$ takes the path to its first entrance through $R/2$ without crossing the upper cap in between. Thus any remaining late address must first visit a small origin with a finite exit. This proves the claim using Hou's input.

For the second input, use the same marked set on $R>\sqrt X$. The fraction of marked sites is already exponentially small in $k$, even with the logarithmic factor and discarded mass in Lemma 4. On $R\le\sqrt X$ use instead $\lfloor5j/3\rfloor$ steps. There is no possible upper crossing since $1+5b/3<2$. A failed drop leaves the state above $R/2\ge y/2$ throughout these steps. Theorem 1 with slack one bounds those sites by $O(R^{0.93084})$. The single-set consequence of Lemma 4 costs $O((1+j)^2 R^{-0.06916}+R^{-0.0691})=O(R^{-0.0691})$. Sum as before.

**Elementary alternative.** If $M\gg k^2$, the first version above gives the weaker bound $O_\delta(k^2 M^{-\delta})$ for the passage error without either uniform first-entrance input. Check only levels obtained by $R'=2^{\lceil\lambda\log R\rceil}$ down to $M$, truncating the final drop at $M$, where $pa<\lambda<1$. The same binomial calculation gives entry through $R'$ in $j$ steps, and the total number of steps on previous successful blocks is $O_\delta(k)$. At a first failure with landing $y$, fixed arrival time $s\ll k$ and odd count $d$ before it, a source $z$ satisfies
$$
 z\le 2^s y/3^d\le z\exp(O(k/R)).
$$
All earlier states exceed $R$, so this follows by multiplying the actual step ratios. Only $O(1)$ values of $d$ can work at a fixed time and site in one source octave. Thus the multiplicity is $O_\delta(k^2 X/R)$ after summing over times. The marked-site bounds sum geometrically, giving the asserted loss. This is the first-failed-block argument in [the cut calculation](../rigidity/cut-flow.md#2-polynomial-cost-of-stopping-short) with the separate early cap removed through time $k$. It uses the same Diophantine input as before **if** one chooses to reduce the high columns or the words. The passage estimate itself is elementary.

A slower decay of $U_D$ than any negative power of $D$ would still suffice for boundedness. The difficulty is obtaining even this amount of decay.
