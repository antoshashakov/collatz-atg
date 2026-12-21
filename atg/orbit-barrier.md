# A moving barrier around an individual orbit

**Paper result for boundedness.** This argument removes the condition on the minimum odd count of a whole component in [the sparse switch theorem](sparse-boundary.md). It applies to **any** one unbounded positive shortcut orbit. Other paths in the same component may have arbitrarily smaller starts at the same time. We impose a comparison on every future clock, including the clocks before the paths meet.

## 1. A price with no reference to the component minimum

Write $x_t=T^t x_0$, and let $p_t$ count odd departures before date $t$. Assume $x_0$ has unbounded orbit, so all the states are distinct. Define
$$
 \gamma=\log_2 3,\quad \lambda=\gamma-1,\qquad
 b_t=x_t/W(x_t)=(x_0/W(x_0))3^{p_t}2^{-t},
$$
with the same infinite correction $W$ as in [the phase estimate](phase-packets.md). Use its clocks $h,p$ with reference $x_0$, so $h(x_t)=t$ and $p(x_t)=p_t$.

A site $y$ at time $t$ is now retained only if
$$
                 p(T^i y)\ge p_{t+i}\quad\text{for all }i\ge0 . \tag{1}
$$
Let $F^+_{t,k}$ be the set of such sites with $p(y)=p_t+k$ and put
$$
 n_t(k)=|F^+_{t,k}|,\quad
 r_t(k)=\frac{n_t(k)}{3^k b_t},\qquad
 S_t^+=\sum_{k\ge0}r_t(k),\qquad
 Z_t=b_t S_t^+.                                                 \tag{2}
$$
The label $+$ in this note refers to (1). The reference site itself is included. The price is finite and $S_t^+\to0$ by domination by the full $S_t$ in the phase estimate.

There is a direct interpretation of $Z_t$ using only ordinary integers and a single reference path. Set $A_i(y)=3^{o_i(y)}2^{-i}$ for the first $i$ shortcuts. Then
$$
 Z_t=\lim_{d\to\infty}
 \sum_{\substack{T^d y=x_{t+d}\\
       A_d(y)/A_i(y)\le A_d(x_t)/A_i(x_t),\ 0\le i\le d}}
                  \frac{A_d(y)}{A_d(x_t)}.                      \tag{3}
$$
The sums are over positive integers. They increase with $d$. Indeed the quotient of the gains from date $i$ to the common target equals $3^{p_{t+i}-p(T^i y)}$. Thus (1) is exactly the family of suffix comparisons in (3). The weight in (3) is $3^{-k}$. Every site at the same clock eventually meets the reference at the same date, and afterwards all the comparisons are equalities.

## 2. Result

If the upper possible exponential rate is attained in the sense that
$$
              \frac{\log_2 x_t}{t}\longrightarrow\lambda,
         \quad\text{equivalently}\quad \frac{p_t}{t}\to1,
$$
then at infinitely many even departures $t$ with arbitrarily long following odd runs, both $Z_{t+1}$ and $Z_t$ stay bounded and
$$
      \boxed{\quad Z_{t+1}-Z_t/2\ \ge\ 1/5-o(1).\quad}             \tag{4}
$$
Here $b_t=2 b_{t+1}$ at such a switch. In particular $S_{t+1}^+-S_t^+\ge (1/5-o(1))/b_{t+1}$ on that subsequence. A stronger conclusion below compares $Z_{t+1}$ with $Z_t$ itself.

If the gaps between successive even departures tend to infinity, let $t$ range through *all* the late even departures. With $F$ from [the negative basin estimate (4)–(5)](sparse-boundary.md#2-only-a-finite-negative-basin-occurs-in-any-fixed-cell),
$$
       Z_{t+1}\longrightarrow4F/3,\qquad Z_t\longrightarrow4F-3.
                                                                    \tag{5}
$$
In particular $Z_t-Z_{t+1}\to 8F/3-3>1$. The price (3) cannot then be slowly varying. We do not prove that all escape paths have a slowly varying price.

## 3. Tightness at a lower exponential contact

Suppose at a date $a$ that
$$
           b_{a+j}\ge B_j=b_a 2^{\eta j}\quad(j\ge0)             \tag{6}
$$
with $0<\eta<\lambda$ fixed. This constrains the **chosen orbit only**. We will prove
$$
 \boxed{\quad
 S_{a+j}^+\ll_\eta (1+j)/B_j,\qquad
 \sum_{k\ge K}r_a(k)\ll_{\eta,A}\frac{(1+K)^{-A}}{b_a}
                  \quad(A>0).
 \quad}                                                         \tag{7}
$$

First let $u=a+j$, $N=3^k b_u$ and $y\in F^+_{u,k}$. By the corrected height identity, $1/q(T^i y)\ge b_{u+i}\ge B_j 2^{\eta i}$ for all $i$, where $q=W/y$. The absolute lower bound on $W$ along every escape gives $T^i y\ge c_0 B_j 2^{\eta i}$. Consequently
$$
         0\le N-y=N(1-W(y))\ll_\eta N/B_j,
               \qquad r_u(k)\ll_\eta 1/B_j.                    \tag{8}
$$
For the second assertion count integer points in the interval, using $N\ge B_j$. This estimate is independent of the minimum in the rest of the component.

Let $c_u(k)$ count the sites in this cell congruent to $2\bmod3$, and put $e_u(k)=(3c_u(k)-n_u(k))/(2N)$. Write $\epsilon_u=p_{u+1}-p_u$ and use zeros at negative cell indices. The exact recurrence is
$$
 r_u(k)=\tfrac12 r_{u+1}(k-\epsilon_u)
       +\tfrac12 r_{u+1}(k+1-\epsilon_u)
       +e_{u+1}(k+1-\epsilon_u).                                \tag{9}
$$
An admissible successor with a predecessor of nonnegative offset supplies that predecessor, since the only extra comparison in (1) is the initial one. This proves the formula separately for the even and odd branches.

The signed error has a useful gain when the offset is large:
$$
 \begin{split}
    |e_{a+j}(k)|&\ll_{\eta,A} B_j^{-1}(1+k)^{-A}
                              \qquad(k\ge C_\eta(1+j)),\\
    \sum_{k\ge0}|e_{a+j}(k)|&\ll_\eta (1+j)/B_j .                 \tag{10}
 \end{split}
$$
Indeed the interval in (8) can have length $H=C'_\eta N/B_j$ with $C'_\eta\ge2$. One may extend from the actual left endpoint within positive integers to cover that length. Since $b_{a+j}\le b_a 2^{\lambda j}$,
$$
          \gamma k \le\log_2 H
              \le\gamma k+(\lambda-\eta)j+\log_2 C'_\eta .
$$
For $k\ge C_\eta(1+j)$ this gives $\lfloor(\log_2 H)/2\rfloor\le k$ by $\gamma<2$.

Apply [the same-clock progression coupling](../rigidity/local-transport.md#2-a-uniform-local-mean-identity) on the interval of length $H$ with modulus three. It matches the two shortcut clocks and the actual terminal integers by time $\lfloor(\log_2 H)/2\rfloor$, except on $O_A((\log H)^{-A})$ of the samples. If one of the pair is in this cell the other starts with identical $h$ and $p$. For each of the early dates $i\le k$ the moving offset can decrease by at most $i$. In particular it remains nonnegative through the comparison, regardless of the initial words. The remaining conditions in (1) agree since the terminal points match. Thus the coupling applies to **this** cell indicator. Dividing the resulting discrepancy by $2N$ proves the high-offset bound. For lower offsets sum (8), since $|e_u(k)|\le r_u(k)$.

Summing (9) and using nonnegativity gives $S_u^+\le S_{u+1}^++\sum_k|e_{u+1}(k)|$. Iterate to infinity, using $S_u^+\to0$ and the geometric tail in (10). This proves the first assertion of (7). For the second, iterate (9) from offsets $k\ge K$ for $l=\lfloor c_\eta K\rfloor$ steps with $c_\eta>0$ sufficiently small. All intermediate offsets are at least $K-l$, hence above $C_\eta(1+j)$ at each date $j\le l$ for sufficiently large $K$. The averaging step consists of two half-weighted translations and cannot amplify the sum over a tail. The cost at the last date is at most $S_{a+l}^+\ll_\eta (1+l)2^{-\eta l}/b_a$. The total intervening errors cost $O_{\eta,A}((1+K)^{-A}/b_a)$ by the first assertion of (10) with a larger exponent. Increasing the constant covers bounded $K$.

## 4. Exact limiting price changes

Use even departures $t$ with $a=t+1$ satisfying (6), followed by runs of $R\to\infty$ odds from $z=x_a$. At $a$ define $J$ by $j\ge0$ and $3^j(z+1)-1\in F^+_{a,j}$. It contains 0; we allow the possibility that 1 is absent. Write $G=\sum_{j\in J}3^{-j}\in[1,3/2]$. For each fixed $k$, at all sufficiently late selected switches,
$$
            n_a(k)=\sum_{j\in J}c_{k-j},\qquad
            n_t(k)=\sum_{j\in J}c_{k+1-j}.                       \tag{11}
$$
Here $c_i$ is the negative basin count in (4) of [the switch calculation](sparse-boundary.md), zero for $i<0$.

We spell out the effect of the barrier on that proof. The widths (8) at $a$ are $O_\eta(3^k)$. The same holds at $t$ since each retained successor is compared with the reference starting at $a$, and the first departure adds at most $O(1/b_a)$ to the loss. A site at $a$ therefore has the form $3^k(z+1)-v$ with $v$ in a finite set. During the all-odd run it has at most $k$ even departures by (1). Its first $R$ parities are those of $-v$, so eventually the fixed possibilities all reach $-1$ with at most $k$ even departures. At that meeting the corresponding positive trajectory meets the copy marked by $j=k-e(v)$. Both directions of this correspondence obey (1): the offset on the initial segment of the copy stays equal to $j$, and on the lifted negative segment it decreases by at most $e(v)$ from $k$. Thereafter the sites agree.

At $t$ the lifted expression is $2\cdot3^k(z+1)-v$ and the allowable number of even departures is $k+1$. At each positive date through the following run the offset is $k+1$ minus the number of even departures so far. The same argument applies with $j=k+1-e(v)$, using at least one step before comparing with a copy at $a$. This proves (11).

The second assertion of (7) allows summing (11) for $Z_a$. It also applies to $Z_t$ with a constant loss, since $b_t=2b_a$ and (9) with $\epsilon_t=0$ bounds a tail at $t$ by twice the corresponding tail of $r_a$. The resulting formulas are
$$
     Z_a=FG+o(1),\qquad Z_t=3(FG-1)+o(1).                        \tag{12}
$$
Indeed the formal convolution tails are $O((2/3)^K)$ uniformly in $J$ by $c_i\le2^i$. The lower and upper bounds $11144/6561\le F<26/15$ from the [integer replay](phase-packets.json) now give **both**
$$
           Z_a-Z_t/2\ge 1/5-o(1),\qquad
           Z_t-Z_a\ge 2F-3-o(1)>0.39                            \tag{13}
$$
for all sufficiently large selected dates.

Under $\log_2 x_i/i\to\lambda$, the corrected heights have the same log rate. For any $0<\eta<\lambda$ the sequence $b_i 2^{-\eta i}$ tends to infinity at rate $\lambda-\eta$. The log of its future minimum has that rate as well. It can increase only at a last minimum, by at most $\lambda-\eta$ each time, and only on an odd departure. The total number of even departures through $h$ is $o(h)$. Thus the runs of odds containing such increases have unbounded length. Their first dates also minimize the remaining sequence because it is strictly increasing on each run. They satisfy (6), giving (4) and (13).

If the successive gaps between even departures tend to infinity, (6) holds at every sufficiently late run start with $\eta=\lambda-\gamma/4>0$, using spacing at least four. The copy at $j=1$ is now present by the actual meeting at the next isolated switch, and retains offset 1 until that switch, then reaches offset zero. Every fixed $j\ge2$ is excluded as in [the coherent case](sparse-boundary.md#4-a-coherent-switch-and-the-sparse-case). At the next run its copy would require $(3^j+1)/2\le2^j$. Hence $G\to4/3$, proving (5).

## 5. A last negative offset rules out all low competitors

**Prior result.** [S. Ullrich, n-43e60a6cc3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-43e60a6cc3) proved the two-site description and eventual tracking assuming separation in the **minimum phase word**. The diameter bounds and offset test below agree with that calculation. Here we begin with separation in the **ordinary trajectory word** and deduce that the minimum word must coincide. The last crossing also works at a finite terminal clock in §6.

There is an exact consequence at a **fixed** spacing threshold, with no condition on $D_t$. Suppose on a tail of an unbounded path there are at least two odd departures between successive even departures. Equivalently both $00$ and $010$ are eventually absent. On that tail, after discarding a finite initial segment, we have
$$
             P_t=p_t\quad\text{at every date},                    \tag{14}
$$
where $P_t$ is the least odd count in the **unrestricted** component layer of [the phase argument](phase-packets.md#5-the-bottom-occupied-cells). Thus the entire component above each such date already satisfies (1). At an even date the full bottom consists of precisely two adjacent sites, and on every odd departure the full bottom is the reference site alone.

Here is the proof. Let $s$ be any sufficiently late even date and put $a=s+1$. For $y\in F^+_{a,0}$ let $d_i$ be the date of the $(i+1)$st even departure of $y$, starting its clock at zero. By (1) and the spacing condition,
$$
                         d_i\ge 2+3i .
$$
Even departures continue indefinitely since no positive integer has an infinite all-odd suffix. In shifted coordinates the shortcut sends $v+1$ to $3(v+1)/2$ on an odd departure and to $(v+1+1)/2$ on an even one. Dividing out the slope and telescoping gives
$$
 b_a-y-1=\sum_{i\ge0} 2^{d_i}3^{-(d_i-i)}
           \le\sum_{i\ge0}(2/3)^{2+3i}3^i=4 .                    \tag{15}
$$
For the limit, $T^j y/A_j(y)\to1/q(y)=b_a$ by the product identity, and $A_j(y)\to\infty$ since $T^j y\to\infty$ and the initial product is bounded below. The left side of (15) is strictly positive. Every candidate $y$ is $3\bmod4$ since it begins with two odds. The interval $[b_a-5,b_a-1)$ contains at most one such integer. Hence $F^+_{a,0}=\{x_a\}$.

If a site of the same unrestricted phase as the reference had a **negative** offset on the late tail, follow it until the **last** negative offset. Such a last date exists because sites at equal shortcut phase eventually meet synchronously. Call it $s$. At that date the offset is $-1$, the reference departure is even, the competing departure is odd and the next offset is zero. The successor of the competitor is now in $F^+_{s+1,0}$ and therefore equals $x_{s+1}$. But $x_s$ is the image of an odd departure, so $x_s\equiv2\bmod3$ and $x_{s+1}\equiv1\bmod3$. The competing odd step cannot have that image. This proves (14).

For the exact cardinality at all subsequent bottom layers use the following calculation.

### 5.1. Exactly two sites at even dates

After (14), any bottom member at time $i$ belongs to $F^+_{i,0}$. If the next two reference departures are odd then (15) proves uniqueness at $i$. Also, at an even date, any **even** bottom member must equal the reference by halving into the unique next bottom.

Write $E(y)=1/q(y)-y-1$. At an even date $s$ the same computation as in (15) gives $0<E(y)\le9$ on the bottom since $d_i\ge3i$. For $x=x_s$ itself we have $E(x)>1$ from the first term. Thus another member would have to be $y=x+d$ with
$$
 d=E(x)-E(y),\quad d\ {\rm odd},\qquad
 d\in\{-7,-5,-3,-1,1,3,5,7\}.
$$
The reference begins $011$, so $x\equiv6\bmod8$ and $T^3x=(9x+10)/8$. The full three-bit calculation is as follows.

| $d$ | First letters for $y$ | Result |
|---|---|---|
| $-1,7$ | $100$ | Two even steps in the first three contradict the barrier. |
| $-7,1$ | $111$ | The bound below eliminates $-7$. The value $1$ gives a real member. |
| $-5,3$ | $101$ | The counts agree after three steps. The new difference is $(9d-3)/8$, respectively $-6,3$. |
| $-3,5$ | $110$ | The counts agree after three steps. The new difference is $(9d-5)/8$, respectively $-4,5$. |

With $111$ at the start we have $d_i\ge\max(3+i,3i)$ for the even dates of $y$. Hence
$$
 E(y)\le8/27+16/27+\sum_{i\ge2}(8/9)^i=8.
$$
The difference $-7$ would give $E(y)=E(x)+7>8$. On the other hand $y=x+1=2x_a+1$ has image $3x_a+2$. Since the odd run from $x_a$ ends with $01$, that image meets $x_a$ at equal time and with one fewer odd step by [the first-switch identity](phase-packets.md#6-a-compulsory-extra-branch-beyond-the-all-odd-limit). This exactly compensates the initial extra odd step, proving membership.

A nonzero even difference $-4$ or $-6$ at the new date cannot persist. At an even reference date both would halve into a unique bottom. At an odd date followed by another odd date the bottom is already unique. At an odd date followed by an even date both would take an odd step, giving difference $-6$ or $-9$ at that even date. The first is impossible by even uniqueness there, and the second by the width bound.

A surviving odd difference 3 or 5 forces the new reference departure to be even. Otherwise the rival would be even and its odd count would fall below the minimum. The table therefore applies again with the *same* difference, forcing the reference to repeat $011$ forever. This cannot happen on a positive integer: under each triple $x\mapsto(9x+10)/8$, so $x+10$ would be divisible by $8^m$ for every $m$. This completes the exclusion.

Finally each odd departure from the bottom is forced to be odd for all members by (14). Advancing to the next even reference date injects them into its bottom, and the images are $2\bmod3$. The bottom there is precisely $\{x_s,x_s+1\}$ with $x_s\equiv2\bmod3$. Only one image is possible. This proves the singleton assertion at every odd date.

## 6. A finite word and the true weighted row

There is no need to assume escape in the exclusion in §5. For a reference word of length $d\ge2$ beginning with two odds and containing neither $00$ nor $010$, set $x_i=T^i x$, $Y=x_d$. For each $0\le i\le d$ consider **all** positive $y$ with $T^{d-i}y=Y$. Put $k=p_d(x)-p_i(x)-p_{d-i}(y)$, using $p_j(v)$ for the odd count before date $j$ from $v$. Then $k\ge0$ and the following description is exact.

* At an odd departure of the reference, or at the terminal date, only $x_i$ has $k=0$.
* At an even departure, the members with $k=0$ are $x_i$ and possibly $x_i+1$. The extra member occurs exactly when the **next** even departure and the odd departure after it both occur before the terminal date.

Here are the finite endpoints of the proof. The offset $k$ evolves by the rival parity minus the reference parity, and ends at zero. Use
$$
 E_{d-i}(y)=(Y+1)/A_{d-i}(y)-y-1
     =\sum_{l}2^{d_l}3^{-(d_l-l)}
$$
with only the even dates present in the finite word. This follows from the same shifted telescoping identity. For zero offset at $a=s+1$ after any reference even date $s$, with all later offsets nonnegative, the bound is now $0\le E_{d-a}(y)<4$. If at least two departures remain, the first two must be odd and the interval of length four is half open as before. With zero or one departure remaining the fixed odd count already gives uniqueness. Thus the last negative offset is impossible by the same trit contradiction, since every reference even step is preceded by an odd one.

For a bottom member at an even date the bound becomes $0\le E<9$ with $E(x_i)\ge1$. In particular no difference greater than 8 or less than $-7$ is possible. Even candidates are unique. With at least three steps remaining, the table in §5.1 applies unchanged, using $E(y)<8$ for the opening $111$. A nonzero even difference at the new date is excluded exactly as there, with a single remaining odd step handled by injectivity. Differences 3 and 5 would persist until time runs out. They cannot end at an odd departure or the common terminal vertex. With only the reference letters $0$ or $01$ remaining, the bottom is unique: the latter has image $(3x_i+2)/4$, while a rival $10$ has image $(3y+1)/4$, and these cannot agree modulo three after multiplying by four.

It remains to time the extra member. After one step from $x_i+1$ its image is $3z+2$ for $z=x_{i+1}$. This relation persists through the reference odd run. If the next even departure occurs, the resulting pair after halving is $v,3v+1$. If another departure remains, $v$ is odd and they coincide on that next step, which uses one odd departure on the reference and none on the rival. The net odd counts then agree, with no earlier meeting. This proves the pair criterion. Odd-date uniqueness follows by the injection through odd steps used in §5.1, ending either at the next even date or the terminal vertex.

Combining this classification with [the finite power bound (7)](arrival-power.md#4-what-the-comparison-costs-on-separated-paths) controls the full exact-time inverse sum at **each suffix** with no omission of competitors:
$$
       1\le\sum_{T^{d-i}y=Y}3^{-k}\ll1,\qquad
       \sum_{T^{d-i}y=Y,\ k\ge K}3^{-k}\ll3^{-0.091K}.
$$
The power bound also gives a [direct strengthening of (7)](arrival-power.md#5-the-actual-moving-barrier) without progression coupling. The finite and infinite statements are paper arguments. The [integer replay](orbit_barrier.py) checks the suffix calculation and power constants independently.

## 7. Scope and comparisons

The strict comparison for words beginning with two odds belongs also to [the independent reverse-gap argument](../rigidity/sparse-winners.md). It handles other durations and yields simultaneous trit and ordinary positive-shell bounds. Here we classify **all** suffix ties, including the compulsory pairs, and calculate the two boundary changes of the row sum. The direct first-switch identity, antecedents and query trail are recorded in [the phase calculation](phase-packets.md#6-a-compulsory-extra-branch-beyond-the-all-odd-limit) and [the sparse calculation](sparse-boundary.md).

For boundedness, a theorem forcing the left side of (4) to be at most $1/5-\epsilon$ throughout each sequence of long-run contacts would preclude maximal-rate escape. The exact finite words prevent deriving such an estimate just from spacing, the barrier and a long but finite positive realization. Intermediate growth would still require a separate argument. Neither a rank saving on the actual stay matrix nor a Lean proof of boundedness follows from these comparisons.
