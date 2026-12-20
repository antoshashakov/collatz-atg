# A linear number of prescribed odd steps

[Original stopped comparison](../research/anchors.md) · [Finite replay](linear_anchors.py) · [Data](linear-anchors.json) · [Handoff](handoffs/linear-anchors.json)

[Proof with Tao's public estimate for logarithmic prescriptions](tao-clock.md) · [Exact limiting profile at a linear cap](cap-profile.md)

**Paper deduction with an external mixing input.** Let $X=2^k$ and $a=\log_2 3$. The average of any invariant bit on $[X,2X)$ can be recovered up to $O_A(k^{-A})$ for every fixed $A>0$ using a weighted family of inputs of the form $2^h A'-1$. One can take

$$
 h=\lfloor\alpha k\rfloor,\qquad
 0<\alpha<\frac{2-a}{4}=0.10375937\ldots .
$$

The references therefore have a **linear** prescribed initial climb. In fact, after that initial segment one may choose the offset in $3^h A'+c$ arbitrarily in $[-3^h,3^h]$, even separately on many high-digit blocks. The remaining problem is to find a family with vanishing bad fraction. Uniformity across the choice of offsets also limits how much such a choice alone can help.

## 1. Precise transfer

Let $g$ be any $[0,1]$-valued function constant along shortcut edges $x\mapsto T x$ with both ends in $[1,L]$, $L\ge8\cdot3^k$, or an invariant function on all positive integers. In particular $g$ can be the complement of either of the [finite bits](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). Put

$$
 B_k=2^{-k}\sum_{2^k\le x<2^{k+1}}g(x),\qquad
 \pi_h(s)=2^{-s}\binom{s-1}{h-1}\quad(s\ge h).
$$

Choose integers $n,h\ge1$, $h\le m<k$, $d,b\ge0$ with $d\le k-m$. For each $h\le s\le m$, partition the octave $[2^{k-s},2^{k-s+1})$ of $A'$ into $2^{d_s}$ equal blocks with $0\le d_s\le d$. On each block choose an integer $c_s(A')$ of absolute value at most $3^h$ constant throughout that block. Define

$$
 \mathcal A_k(c)=
 \sum_{s=h}^{m}\pi_h(s)\,
 2^{-(k-s)}
 \sum_{2^{k-s}\le A'<2^{k-s+1}}
 g\big(3^h A'+c_s(A')\big). \tag{1}
$$

Here all arguments are positive. The choice $c=-1$ gives the same sum with $g(2^h A'-1)$ because
$T^h(2^h A'-1)=3^h A'-1$ along the all-odd prefix. This is exactly the reference sum of [the earlier comparison](../research/anchors.md#2-one-family-of-smaller-inputs-controls-the-rank-one-error) for the bad bit.

**Finite bound.** For independent gaps of law $\Pr(G=e)=2^{-e}$ on $e\ge1$, let $S_j$ denote a sum of $j$ such gaps. Use $E_{n,q}$ as defined below. Then

$$
 \boxed{\quad
 |B_k-\mathcal A_k(c)|
 \le \Pr(S_h>m)+\Pr(S_{n+h+1}>k-d-b)
                +2E_{n,n+h}+3\cdot2^{-b}.
 \quad} \tag{2}
$$

The $b$ here counts spare low digits, unrelated to an arithmetic tensor denominator. The same estimate holds simultaneously for every selector of the indicated form. There is no factor counting the choices or the blocks.

**Linear range.** For the $\alpha$ above choose

$$
 \frac{a\alpha}{2-a}<\beta<1/2-\alpha,\qquad
 n=\lfloor\beta k\rfloor,\quad m=\lfloor k/2\rfloor,\quad
 d=b=\lfloor\eta k\rfloor
$$

with $\eta>0$ sufficiently small that $2(\alpha+\beta)+2\eta<1$. Both tails in (2) then decay exponentially by the exponential moment of the gaps. For some fixed $\delta>0$, $a(n+h)\le(2-\delta)n$. With the mixing input, (2) gives $|B_k-\mathcal A_k(c)|=O_A(k^{-A})$ for every fixed $A>0$. For example, $\alpha=1/10$, $\beta=39/100$, $\eta=1/200$ work for all sufficiently large $k$.

## 2. The external input and what it actually says

For a gap word $G=(G_1,\ldots,G_n)$, let $p_i=G_1+\cdots+G_i$, $p=p_n$, and

$$
 V(G)=\sum_{i=1}^n3^{i-1}2^{-p_i}.
$$

Powers of two in the denominator are units in the trit rings. For $q\ge n$, compare the joint law of $(V(G)\bmod3^q,p)$ with the law that keeps $(V(G)\bmod3^n,p)$ and fills the remaining $q-n$ trits with independent uniform trits. Write $E_{n,q}$ for their total variation distance, normalized to lie in $[0,1]$.

We use [*Syracuse offsets at the entropy threshold*, Theorem 1, p. 1](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=1), linked in [Principia n-3682918bba](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3682918bba). The statement in that attachment, dated 15 December 2026, covers the indicated gaps and total clock, even with finitely many additional clock observations. Its upper bound is $E_{n,q}\ll_{\delta,A} n^{-A}$ whenever $a q\le(2-\delta)n$. Our use needs only the total clock. This is a manuscript input, with no claim of independent verification of its analytic proof. The finite inequality (2) is valid with the exact distance regardless of that estimate. A more limited range is discussed in [n-6c8ada1e30, Theorem 8](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6c8ada1e30).

Two cautions matter. The low trits have a nonuniform law. Also the theorem measures error **averaged with the clock**, and gives no uniform estimate on every individual clock or at a prescribed positive integer.

## 3. Proof by two stopped words

Take independent $G$ as above, a second word $D$ of $h$ gaps with sum $s$, and $R\ge0$ with $\Pr(R=i)=2^{-i-1}$. Set

$$
 \ell=1+p+R,\qquad t=\ell+s,\qquad H=n+h+1.
$$

The word of an input is the list of parities of its successive departures. Number positions **backwards** from 1 at the last departure. Use a length-$t$ word with a 1 at position 1, then $n$ further ones at gaps $G$, then $h$ further ones at gaps $D$, then $R$ zeroes. In forward time this stops at the $H$-th odd input. The initial $R$ forward zeroes are essential. The probability of this particular word is $2^{-t}$. Also $t$ has law $S_{n+h+1}$.

For $t\le k$ each such word corresponds to exactly one residue $u$ modulo $2^t$, by the [binary lifting rule](aligned-network.md). Conditional on the word, the uniform octave input is $x=2^t z+u$ with $2^{k-t}\le z<2^{k-t+1}$. The output is $3^H z+B$ for an integer $B$. Multiplying out the affine branches, a 1 in reverse position $i$ contributes $3^{j-1}2^{-i}$ when it is the $j$-th reverse 1. Hence

$$
 B\equiv
 \frac12+\frac32 V(G)+3^{n+1}2^{-1-p}V(D)
 \pmod {3^H}. \tag{3}
$$

For the reference use $s$ as before, but start directly at $3^h A'+c$. In this paragraph $c$ is fixed on the selected block. Stop after $n+1$ odd inputs. Its reversed word has the 1 at position 1, gaps $G'$ of length $n$ with total $p$, and $R$ zeroes at the end. The length is $\ell$. Let $A'=2^\ell z+u'$, with $0\le u'<2^\ell$. Since $3^h$ is odd, the prescribed parity word determines exactly one such $u'$ for every $c$. Its output is $3^H z+B'$ with

$$
 B'\equiv
 \frac12+\frac32 V(G')+3^{n+1}2^{-\ell}c
 \pmod {3^H}. \tag{4}
$$

Take $G'$ with the law of $G$ given $p$. We now specify its coupling. Both translations of the free term $V(G)$, after removing the common $1/2$ and coefficient $3/2$, are multiples of $3^n$ modulo $3^{n+h}$. Conditional on $p,D,R$ and the block, the translations are fixed. The resampled measure from §2 is unchanged by either translation because the bottom $n$ trits are unchanged. The triangle inequality bounds the total variation distance between (3) and (4), averaged over these parameters, by $2E_{n,n+h}$. Indeed the conditional distance to the resampled law depends only on $p$, and the average over $p$ is exactly $E_{n,n+h}$. Drawing $D,R$ independently and then a uniform block depending only on $s$ preserves this average. Couple (3) and (4) to equality outside this error. Conditional on a coupled residue, draw the remaining word according to its conditional distribution. This preserves the correct marginal laws of both words.

It remains to check the integer lifts, the weights and the endpoints.

* Restrict to $s\le m$ and $t\le k-d-b$. The discarded mass is bounded by the two tails in (2). A missing reference when $s>m$ is counted as zero. On the retained range each block of $A'$ has at least $\ell+b$ free low digits. In either sampling, conditional on the same block, $z$ is uniform on the same interval of $2^{k-t-d_s}$ consecutive integers, at least $2^b$ of them. In the source one simply divides its $z$-interval into the same number of blocks. The reference word has probability $2^{-\ell}$ conditional on $s$ and the block, exactly the mass of the unique low residue. The factor $\pi_h(s)$ comes from the independent sum of the $D$ gaps. Thus the two restricted averages have precisely the required weights.
* From the affine formula, $0\le B<2\cdot3^H$. Indeed the initial term $3^H u/2^t$ is below $3^H$ and the reverse sum is less than $3^H$. For the second word the initial residual term is $3^{n+1}(3^h u'+c)/2^\ell$. Therefore $-3^H\le B'<3\cdot3^H$, including the possibility of a negative intercept. On a coupled pair, $(B-B')/3^H$ is an integer of absolute value at most 3. Translating the uniform $z$ interval by that integer loses at most $3\cdot2^{-b}$ in comparing averages of functions taking values in $[0,1]$.
* The compared paths are internal. For the shortcut, $T^j x+1\le(3/2)^j(x+1)$. On the source $x+1\le2^{k+1}$ and $t\le k$. For the reference, $3^h A'+c\le3^h 2^{k-s+1}$ and $\ell\le k-s$, while $s\ge h$. The common cap covers both. If the reference is written $2^h A'-1$, its initial $h$ odd steps also fit under the cap. In the comparison of translated intervals, use only their intersection and bound the unmatched endpoints by the interval loss. This never requires a value outside the actual two intervals.

On the matched part the terminal integers coincide, so the invariant values coincide. This proves (2).

## 4. Why the price of an offset choice matters

For each $s$ and block let $D_{\min}$ and $D_{\max}$ be the minimum and maximum block averages in (1) over the admissible $c$. Apply (2) separately to the minimizing selector and the maximizing selector. Their weighted mean difference is at most twice the right side of (2). In the stated linear range the difference is smaller than every power of $1/k$. In particular optimizing many high-digit blocks is legitimate, but it cannot create a positive average advantage over a fixed offset at these scales.

It is invalid to choose the offset after seeing the entire low residue $u'$. This would change the multiplicity $2^{-\ell}$ in the second sampling. Likewise it is invalid to choose a clock of exponentially small probability and apply the averaged total variation estimate to that clock alone.

## 5. A one-sided upper bound already at a linear cap

Take the fixed $\alpha,\beta,\eta$ of §1 and allow $L\ge c_0 X$ for **any** fixed $c_0>0$. For starts above the cap use the exit convention. For $g=1-c_L$, the indicator of entering a nontrivial cycle before leaving the cap, we have

$$
 B_k\le\mathcal A_k(c)+O_A(k^{-A})\qquad(A>0). \tag{5}
$$

For $c=-1$ this upper bound also holds with all-odd inputs $2^h A'-1$. For $g=1-b_L$, the exit bit, the same one-sided statement holds with an additional $O(X/L)$ on the right. The constants may depend on the fixed parameters.

Use the same partial matching as before, retaining a pair only where the terminal integers coincide. For $1-c_L$, if the source leaves early, its contribution is zero. The only loss comes from **reference** paths that exit early. For $1-b_L$ the reverse is true. Let $R_i=3^{s_i}/2^i$ be the slope for $i$ shortcuts, with $s_i$ odd departures. On a block with $p$ free low bits, the first $p$ parities are independent fair bits, also for a start with a fixed odd multiplier and offset. Thus $(R_i)_{i\le p}$ is a nonnegative martingale of mean 1. The affine recursion gives

$$
 T^i y\le R_i y+(3/2)^i-1.
$$

For the source, the probability of an early exit on the retained range is at most $2X/(L-(3/2)^k)$, by stopping at the first slope crossing. This costs $O(X/L)$.

For the reference fix $0<\xi<2-a$. Except on an event of probability exponentially small in $h$, the clock $s$ satisfies $s\ge(a+\xi)h$. On those clocks

$$
 3^h A'+c_s(A')\le 2X\,2^{-\xi h}.
$$

There are $p=k-s-d_s$ free low bits in each block, and the retained suffix length satisfies $\ell\le p$. Its probability of an early exit is at most $2X\,2^{-\xi h}/(L-(3/2)^k)$, exponentially small in $k$. The all-odd prefix for $c=-1$ has its maximum at the end, and the same clock restriction covers it. This proves (5). No conditioning on a successful coupling is used in the martingale estimate. We bound each loss by the whole marginal event.

## 6. Repetition and a cap of $3X$ for the relative-error test

Set $D(u)$ equal to the mean of $g$ over the integers in $[2^u,2^{u+1})$ for real $u\ge1$. Keep one fixed cap $L$ throughout. The label may be any $[0,1]$-valued function invariant on internal edges. For $Y=2^u$ sufficiently large and $L\ge4Y$,

$$
 D(u)=\tfrac12D(u-1)+\tfrac12D(u+a-1)
      +O_A(u^{-A}+Y/L). \tag{6}
$$

### Obtaining the two terms

Use the stopped proof with $h=1,\ n=\lfloor u/10\rfloor$, one block, and truncate at $s\le\lfloor u/4\rfloor$, $t\le\lfloor u/2\rfloor$. There is an exponentially small gap tail. On the source replace the dyadic octave by $[Y,2Y)$. On the reference use $A'\in[Y2^{-s},2Y2^{-s})$.

* In an interval of length $Z$ the number of integers in any one residue modulo $2^i$ differs from $Z2^{-i}$ by at most 1. Thus the low $i$-digit law is within $O(2^i/Z)$ of uniform in total variation. Apply this with $i=\lfloor u/2\rfloor$ to each arm. On the reference $Z=Y2^{-s}\ge 2^{3u/4}$. Equivalently, the retained stopped words correspond to disjoint cylinders. The difference from the ideal weights summed over them is $O(2^i/Z)$.
* At each retained word of length $t$ the source quotient and the length-$\ell$ reference quotient range over integer intervals with endpoints within 1 of $Y2^{-t}$ and $2Y2^{-t}$. Translating by the bounded integer in §3 changes the normalized average by $O(2^t/Y)$.
* The extra exits before the comparison cost $O(Y/L)$. Each arm starts below $3Y+3$, and the maximum additive intercept is below $(3/2)^{u/2}$. Use the slope martingale up to $\lfloor u/2\rfloor$, with the exponentially small change of low-bit law just described.

Now average $c=0,1,2$. The three reference progressions together cover the integers in $[3Y2^{-s},6Y2^{-s})$ up to a bounded number of endpoints. This gives

$$
 D(u)=\sum_{s\ge1}2^{-s}D(u+a-s)+O_A(u^{-A}+Y/L).
$$

Define $D$ arbitrarily in $[0,1]$ below its original range, since only the discarded tail uses those values. Applying the same comparison at $u-1$ eliminates the terms with $s\ge2$ and gives (6). The argument uses the **averaged** offset law. Retaining a fixed offset through repeated substitutions would demand additional trit information.

### Accounting for every substitution

For $u\ge v$ sufficiently large, $L\ge4\cdot2^u$, and any $A>1$, (6) implies

$$
 \boxed{\quad
 D(u)\le\sup_{v-1\le w\le v}D(w)
              +O_A\!\left(v^{1-A}+\sqrt{2^u/L}\right).
 \quad} \tag{7}
$$

There is a corresponding lower bound using the infimum and the negative error. To prove (7) let $U_0=u$ and give $U_i$ independent increments $-1$ or $a-1$ of probability $1/2$ each. This auxiliary walk expands (6). Stop at the first time $\tau$ with $U_\tau\le v$ or $2^{U_\tau}>L/4$. The drift is $-\nu$ where $\nu=1-a/2>0$, so the walk stops almost surely. At the lower end $U_\tau\ge v-1$.

The process $2^{U_i}$ is a nonnegative martingale. Stopping first at a bounded time and then letting that bound grow gives upper-exit probability at most $4\cdot 2^u/L$. For the sum of the cap errors use

$$
 \mathbb E\sum_{i<\tau}2^{U_i}/L
 \le\mathbb E\sum_{i\ge0}(2^{U_i}/L)^{1/2}
 =\frac{\sqrt{2^u/L}}{1-(1+\sqrt3)/(2\sqrt2)}.
$$

For the other error the function $w^{1-A}$ is convex on the positive line. Before stopping, its expected increment is at least $\nu(A-1)U_i^{-A}$ by its tangent line. Sum to $\tau$ first with a deterministic cutoff. The stopped function is at most $(v-1)^{1-A}$, giving

$$
 \mathbb E\sum_{i<\tau} U_i^{-A}
       \le (v-1)^{1-A}/(\nu(A-1)).
$$

Telescope (6) along this stopped walk, using boundedness of $D$ and the two summable error estimates. This proves (7).

**Sharper accounting.** A suggestion from the rigidity lane improves the square root in (7) to $O((2^u/L)\log_2(L/2^u))$. Write $z=\log_2 L$ and use $\phi(w)=2^w(z-w)$. For an increment $\Delta$ the mean of $2^\Delta$ is 1 and the mean of $\Delta 2^\Delta$ is $3a/4-1>0$. Thus the conditional expected decrease in $\phi$ is $(3a/4-1)2^w$. The stopped potential is nonnegative even at the last step, because a crossing above $z-2$ overshoots by less than 1. Telescoping gives the new bound after division by $L$.

For $u\ge 2v$ the cap term is in fact $O(2^u/L)$. Use one stopped comparison as in the proof of (6) with $h=\lceil C_A\log_2 u\rceil$, retaining $s\le u/4$ and $t\le u/2$. By [the logarithmic clock estimate](tao-clock.md) its trit error is $O_A(u^{-A})$. With $C_A$ sufficiently large the clocks $s<ah+2A\log_2 u$ have probability $O_A(u^{-A})$, by the exponential lower tail of $S_h$. Discard these clocks before estimating reference exits. The source costs $O(2^u/L)$ by the slope martingale. On each retained clock the references start below $2^{u+ah-s+1}+3^h$ and cost $O(2^u/L)$ as well. Averaging $c=0,\ldots,3^h-1$ covers the octave for $D(u+ah-s)$ up to endpoints of relative size $O(2^{s-u})$. The clock and boundary estimates for real octaves in the proof of (6) still hold, since each block has at least $3u/4$ free bits up to rounding. At every retained scale $w=u+ah-s$ we have $w\ge 3u/4\ge v$ and $2^w\le 2^u u^{-2A}$. Apply (7) at $w$ with the original square root, now $O(u^{-A})$. Summing the weights proves the improvement.

### Retaining a fixed nontrivial cycle inside the linear cap

Assume for contradiction that a fixed nontrivial cycle $C$ exists. Use the [positive predecessor theorem cited in the original comparison](../research/anchors.md#3-a-sufficient-upper-bound-with-relative-error-for-a-specified-matrix) at a fixed point of $C$ prime to 3. Its prefix estimate implies that at least a fraction $\delta>0$ of every sufficiently large dyadic octave eventually enters $C$. Indeed discard a sufficiently small fixed initial fraction of the prefix and double the remaining predecessors into the octave. The multiplicity is bounded in terms of the discarded fraction.

For each cap define the label

$$
 g_L(x)=\mathbf1\{\text{the orbit eventually reaches }C
                      \text{ and at some time exceeds }L\}.
$$

It is invariant on internal edges. For each fixed $v$, it vanishes throughout $[1,2^{v+1}]$ once $L$ is large enough. This follows from the finitely many bounded paths in that interval which reach $C$. Other paths have value zero by definition.

Take $X$ dyadic and $L=3X$. For a fixed dyadic $B\ge2$ use $2^u=X/B$ in (7). First let $X$ tend to infinity, then let $v$ tend to infinity. The limsup of the mean of $g_{3X}$ on $[X/B,2X/B)$ is at most $C_0 B^{-1/2}$ with a constant independent of $B$. Choose $B$ so large that this is less than $\delta/2$. For every sufficiently large $X$ at least $\delta X/(2B)$ starts in that smaller octave reach $C$ while staying in the cap. Multiply those starts by $B$. The added shortcut steps are all halvings below $2X$. The resulting distinct starts in $[X,2X)$ have $c_{3X}=0$.

Consequently, for $N=X/32$ and the all-ones matrix $\mathbf J$,

$$
 \|H_X(c_{3X})-\mathbf J\|_F^2\ge c_C XN
$$

for some fixed $c_C>0$ on every sufficiently late dyadic scale. In fact if $\delta'X$ starts in the octave have zero label, at least $\delta'X/2-O(1)$ lie beyond $X+\delta'X/2$, and each of these is counted at least $\min(N,\lfloor\delta'X/2\rfloor)$ times. This argument needs no uniform estimate on the maximum of any individual unbounded orbit.

## 7. The remaining upper estimate

The all-ones candidate has rank one, denominator exponent zero, and zero divisible error at every precision. Bound the multiplicity of each integer in the matrix by $N$ and apply (5) on the two octaves with the **same** cap $3X$. For $k+1$ the ratio of the cap to the octave length is $3/2$, covered by (5). We get

$$
 \frac{\|H_X(c_{3X})-\mathbf J\|_F^2}{XN}
 \le \mathcal A_k(c)+2\mathcal A_{k+1}(c')+O_A(k^{-A}). \tag{8}
$$

Here both reference means use the complement of $c_{3X}$. Either can instead use its all-odd inputs. A bound $\mathcal A_k(c)+2\mathcal A_{k+1}(c')=o(1)$ on an unbounded sequence contradicts the lower estimate in §6 under the stated external inputs. This would give **noNontrivialCycle**. For the true bit the same reasoning with no cap eliminates every exceptional component. For the stay bit choose $L/X\to\infty$ and use the additional $O(X/L)$ term. A divergent orbit has positive predecessor density and every such predecessor exits every cap. That version would give **noDivergentOrbit**.

Repeated substitution in (7) takes the upper estimate down to any slowly increasing height $v$. Taking $v$ fixed leaves an error and the constants from the external theorem may be ineffective. Neither the contraction nor a finite verification at the bottom gives a vanishing bound. This is the precise missing step for this approach.

## 8. Exact controls

Run `python atg/linear_anchors.py` with Python 3.10 or later. The [output](linear-anchors.json) checks 2,376 source words and 11,880 reference words including the signed controls, integer lifts, probabilities by clock and the trit translations in the total variation estimate. The omitted clock tails in the three distance checks are explicit. These small examples can have distance greater than $1/2$. They do not verify the external asymptotic claim.

For $X=4096$, $N=128$, $h=2$, $m=6$, the block selectors below split each $A'$ octave in two. Counts in the final three columns are multiplied by $X$. In the signed controls the all-odd reference uses the corresponding shift $d$, since $T_d^h(2^h A'-d)=3^h A'-d$. A plant at 5 stops the path there and marks it bad. All exits are handled at their first occurrence.

| Addend and bit | Cap | Squared error from $\mathbf J$ | All odd | Best offset per block | Worst offset per block |
| --- | ---: | ---: | ---: | ---: | ---: |
| $+1$, cycle | 12288 | 0 | 0 | 0 | 0 |
| $+1$, stay | 12288 | 207273 | 1589 | 1535 | 1673 |
| $+1$, plant at 5 | 12288 | 295767 | 1915 | 1816 | 1983 |
| $-1$, cycle | 12288 | 196511 | 1308 | 1147 | 1416 |
| $+5$, cycle | 12288 | 255497 | 1637 | 1481 | 1808 |
| $+1$, stay | 12754584 | 0 | 0 | 0 | 2 |
| $+1$, plant at 5 | 12754584 | 492806 | 3430 | 3353 | 3487 |

The coupling itself is compatible with several bad controls. In (3) and (4) replace the contributions from the ones by their common signed multiple. The trit mixing still works for addends $-1,5$, which are units at three. A fixed planted defect below all the compared path segments also leaves their equalities intact. In particular, for the retained paired paths with a linear spare-bit budget, even halving at every step would leave the source above the plant. A proof of the desired upper bound must use more about the actual smaller inputs than their common first bits.

The source search used [Mali's literature CLI](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) with the combined local query *Syracuse trit mixing Tao Fourier*. The linked manuscript was checked for the precise total variation statement and normalization. The estimates above do not assert a Lean formalization of that input or of the ensuing transfer.
