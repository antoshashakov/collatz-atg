# A free fit only where the prefix survives

**Paper result on the actual cycle and stay tables.** One may ignore all entries that exit in the first $6k$ steps and fit the others with an arbitrary low-rank matrix, with no accuracy requirement on the ignored entries. At bounded effective rank, vanishing relative Frobenius error there suffices on one unbounded sequence with any $L\ge3X$. With the manuscript synchronization input and logarithmic precision, $o(\sqrt k)$ rank and $o(N)$ error suffice on all large octaves, still for every such cap. No fixed-label pair law is used. The terminal approximation remains open.

[Free rank theorem](relative-volume.md) · [Binary upper mask](binary-mask.md) · [Lean late-stay criterion](../research/late.md) · [Exact controls](binary_mask.py) · [Record](binary_mask.json) · [Handoff](handoffs/active-relative.json)

## 1. Precise relaxation

Let $X=2^k$, $N=X/32$. Use the [finite labels](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps) $f=b_L$ or $c_L$ for any chosen $L\ge3X$. Put $H=H_X(f)$. Let $S$ be the entries $(n,j)$ whose address $n+j$ stays inside the cap through time $6k$ inclusive. Define

$$
 \epsilon_S=\frac1{XN}\sum_{(n,j)\in S}|H_{n,j}-Z_{n,j}-G_{n,j}|^2,\qquad
 \operatorname{rank} Z\le r,\qquad G_{n,j}\in2^q\mathbb Z,\quad q\ge1 .
$$

Here $Z$ has one shared row and column representation. It may be arbitrarily large off $S$. Suppose $2^\beta$ clears every square minor of $Z$, with $\beta=br$ allowed when $2^b Z$ is integral. Set $J=r+\lfloor\beta/q\rfloor$, $R=2(J+1)$. For a direct real approximation $G=0$, omit the arithmetic assumptions and use $R=r+1$ in the synchronization version only.

Any of the following suffices for the corresponding official step.

| Case | Rank and precision | Required error | Scales |
|---|---|---|---|
| Fixed | $J=O(1)$, $q\ge1$ | $\epsilon_S=o(1)$ | any unbounded sequence |
| Growing without synchronization | $J=O(k^a)$, $0<a<1/18$, $2^q>4R$ | $\epsilon_S=O(k^{-1/2})$ | all large $k$ |
| Growing with synchronization | $R=o(\sqrt k)$, $2^q>4R$ | $\epsilon_S=o(1)$ | all large $k$ |

The last line also works on one unbounded sequence admitting reduced approximations $|Q\log_2(3/2)-p|\le1/Q$ with $R=o(Q)$, $Q=o(\sqrt k)$. The same scale selection as in [the relative test, §1](relative-volume.md#1-objects-and-quantitative-test) supplies these when the estimates hold for all large $k$.

Taking the stay label and $Z=\mathbf1,G=0$ recovers a late-exit count. The [checked theorem](../research/late.md) has the earlier deadline $k$, and its paper extension to $6k$ uses the [finite-clock count](../research/late.md#3-a-power-saving-on-a-longer-finite-interval-of-clocks)

$$
 \#\{(n,j): k<\tau_L(n+j)\le6k\}/(XN)=O(X^{-\xi})
 \tag{1}
$$

for an absolute $\xi>0$. This is the only input needed here to increase the deadline from $k$ to $6k$. The case $S$ defined by survival through $k$ works without (1). The cycle implication excludes nontrivial cycles and the stay implication excludes unbounded orbits via the same pair of fixed targets and shortcut conversions as in [the relative proof](relative-volume.md#2-why-two-positive-proportions-persist). The assertions here have not been formalized in Lean.

## 2. A reduction with missing entries

Choose a dyadic $B\le\sqrt k$ and put $Y=X/B$, $l=\log_2 Y$. View the lower array $H_Y(f)$ with **the same** $L$. For an integer $a$ uniformly chosen in $[0,B)$, use upper rows $Bn-a$ and columns $Bj+a$ for $Y<n<2Y$, $0\le j<Y/32$. The first lower row is discarded. The entries match by internal halving. Averaging over $a$ costs a factor at most $B$ in the normalized error because the column determines $a$.

The first $\log_2 B$ steps from $B(n+j)$ simply halve. Failure by time $k$ is equivalent to failure from $n+j$ by time $l$. On every full lower column, the fraction of these failures is $O(Y/L)=O(1/B)$ by the [prefix martingale](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once). The additional missing fraction from (1) is $O(B X^{-\xi})$ on average. Thus for some common phase, the lower matrix has a fit with the same rank and arithmetic data and

$$
 \text{normalized squared error on retained cells } e_0\ll B\epsilon_S,\qquad
 \text{missing fraction } z_0\ll 1/B+B X^{-\xi}+1/Y .
 \tag{2}
$$

Use Markov's inequality for each quantity to get both bounds at once. The absent first row can be assigned zero in the restricted representation.

**Fixed rank.** Take $B\to\infty$ slowly so $B\epsilon_S\to0$. Repeat the [local period proof](local-period.md) on $H_Y$, using a fixed $M$ from that proof and $B_0=256 M^2$. A full-rank local patch either meets a missing entry or has squared error above $M/64$. The count of bad patches is therefore bounded by the same proof with $e_0+M z_0$ replacing the original error. At $Y'=Y/B_0$ it gives

$$
 D_{Y'}/Y'\ll M^3(\log M)^2(e_0+M z_0).
 \tag{3}
$$

This tends to zero. The [arithmetic block test](relative-volume.md#4-the-simultaneous-arithmetic-comparison-on-a-random-block) uses a bounded sample size in the binary rank rule, so the chance of seeing even one missing entry is $O_M(z_0)$. The error on the sample still tends to zero in probability. The same fourth-moment contradiction applies.

**Growing without synchronization.** Choose $M$ as in the local proof using the budget $O(k^a)$, so $M\asymp k^a\log k$, and $B$ dyadic comparable to $k^{1/4}\sqrt M$. The right side of (3) is $O(k^{-1/4}M^{7/2}(\log M)^2)$. A sample of size $O(R)$ per side hits a missing cell with probability $O(R^2 B_0 z_0)=O(k^{-1/4}M^{7/2})=o(1)$ by the phase calculation on $H_Y$. The required sample mean squared error is $O(B_0 e_0)=o(1)$. Take arbitrarily large convergent denominators $Q$ of $\log_2(3/2)$ and $k=\lceil Q^t\rceil$ with

$$
 (1/4-7a/2)^{-1}<t<1/a .
$$

The interval is nonempty exactly for $a<1/18$ in the stated range. Then $R=o(Q)$ and $Q(D_{Y'}+1)/Y'=o(1)$. Apply the real rank rule.

## 3. Growing rank with synchronization and arbitrary caps

Choose $B\to\infty$ dyadic with $B\le\sqrt k$ and $B\epsilon_S=o(1)$. A complete random block in (2) may still hit too many missing entries. We next sample columns with the same low bits and delete a vanishing fraction of whole rows. This is why the last line of the table can use an arbitrary rate $\epsilon_S=o(1)$.

**Delayed profile.** In the lower octave set $g(x)=f(T^l x)$, using the exit convention for $f$ outside the box. The fraction of cells in which $f$ and $g$ disagree on the octave is $O(1/B)$ by the early-exit bound. Under a failed step the two colours of $f$ have positive proportions by [the capped predecessor theorem](prefix-cap.md). Hence the same is true of $g$.

Use the manuscript synchronization estimate [cited in the anchor construction](../research/anchors.md#what-is-known-about-pairs), in the form $F_l(t)\ll\sqrt{(1+\log(2+|t|))/l}$. A balanced merger by time $l$ makes the two delayed queries equal even after a prefix exit. Thus the changed-edge fraction of $g$ is $O(k^{-1/2})$. For the rotation calculation the required one- or two-step identities hold except on $O(Y2^{-c l})$ positions for some $c>0$. Indeed for starts through $4Y$ the times $l-1,\ldots,l+2$ are inside the cap apart from a binomial tail, using $T^i x\le x3^{s_i}2^{-i}+(3/2)^i$ and $s_i\le0.55i$. The population through $4Y$ contains complete periods for each of these times. See [the delayed rotation estimate (5)](../rigidity/local-transport.md#4-turning-the-averages-into-an-actual-comparison). The one-step rotation error is therefore $O(k^{-1/2})$ and $Q$ times that error tends to zero.

The [additive coefficient lemma](relative-volume.md#3-small-additive-coefficients-after-removing-a-small-error) and [kernel construction](relative-volume.md#4-the-simultaneous-arithmetic-comparison-on-a-random-block) now give a bounded kernel $K$ of operator norm $O(Q^{-1/2})$. It is within $o(1)$ in mean square of
$g(\lfloor Yx\rfloor+\lfloor Yy\rfloor)-\mu$, where $\mu$ is the logarithmic mean of $g$. Here $x$ is uniform on $[5/4,3/2)$ and $y$ on $[0,1/32)$. The mean stays away from 0 and 1.

**Common low bits.** Draw $s=\lceil C R\rceil$ independent $x_i$ and $s$ independent $y_j$ from these intervals as in the kernel proof. Put
$$
 d=\lceil128\log_2 k\rceil,\qquad
 n_i=\lfloor Yx_i\rfloor,\qquad
 j'_j=2^d\lfloor Yy_j/2^d\rfloor+u ,
$$
where $u$ is one further uniform integer in $[0,2^d)$ common to **all** columns. These ranges fit for all sufficiently large $k$. Each $j'_j$ separately is uniform on $[0,Y/32)$. The rounding changes $g(n_i+\lfloor Yy_j\rfloor)$ on a fraction $o(1)$ in expectation. Indeed condition on $u,y_j$. The shift is below $2^d$ in absolute value and the row is uniform on an interval of length $Y/4$. Enlarge to a complete period of length $Y$, at cost at most four, and apply $F_l$ to get $O(\sqrt{(d+1)/l})=o(1)$. This is an average over entries. A union bound over all $s^2$ changes is unnecessary.

Lift back to rows $Bn_i-a$ and columns $Bj'_j+a$ with another independent common uniform phase $0\le a<B$. By the unchanged entry marginals the expected mean squared error over retained positions of this sample, normalized by $s^2$, is $O(B\epsilon_S)=o(1)$. By (1) the probability of even one exit between $k$ and $6k$ is $O(s^2B X^{-\xi})=o(1)$.

**A complete rectangle survives after deleting few rows.**

* For fixed $u$, the largest possible lower address in row $i$ is $n_i+Y/32-2^d+u$. All tested addresses in that row have the same residue modulo $2^d$. Through time $d$ the iterates are increasing affine functions on this class. If the largest address does not exit then all entries survive through $d$. Its chance of exit is $O(1/B)$ by the prefix martingale, uniformly in $u$, since the row interval contains complete parity periods through $d$. Delete every failing row. The proportion deleted is $o(1)$ in probability.
* For each lower pair, the probability of an exit at any time $d<t\le l$ is $O(2^{-d/20})$ by the [slope tail](../research/layers.md#3-mask-cost-without-a-synchronization-assumption) and enlargement to a complete row period. The bound holds without conditioning on the row deletions. Since $s^2=O(k)$, a union bound makes this probability $o(1)$ for the entire sample. Initial halvings of the lifted addresses stay internal.

Thus with probability tending to one the sampled matrix after the row deletions is entirely in $S$. On it the target is exactly $g(n_i+j'_j)$: in the first $k$ steps the lifted address makes $\log_2 B$ halvings and then $l$ internal steps. The centered surviving targets approximate $K(x_i,y_j)$ within $o(s)$ in Frobenius norm. This follows from the mean square bounds before any deletions.

The same arithmetic rank argument applies to this rectangle. Its total sampled error is $o(s)=o(R)$, so all $R$-minors of the corrected representative vanish. For real rank use the given rank directly. Center the fitted matrix and extend it by zero on the omitted rows. The rank is at most $R$, and the norm cost of the restored rows is $o(s)$ since $K$ is bounded. We obtain the [fourth-moment contradiction](relative-volume.md#5-fourth-moment-and-contradiction) for the **original independent continuous sample**. No assertion of independence after the column rounding or the row deletions is needed.

## 4. The new upper target and the remaining gap

The last proof even permits a separate approximation chosen **after** sampling this rectangle. For every fixed $C$ it suffices to fit the surviving rectangle above to norm $o(s)$ in probability by corrected rank $r$ and the same precision cost, with $R=o(Q)$. One can also delete $o(s)$ rows or columns. This statement uses the specific sampling and delay in §3. It does not allow arbitrary choices of a favourable rectangle.

Two ways to try this arise directly.

* At the first $d$ steps of the lower row all columns have the same parities. Conditional on this word, $T^d(n_i+j'_j)$ is a row intercept plus $3^{s_i}\lfloor Yy_j/2^d\rfloor$, where $s_i$ is the odd count on that row. There are only $d+1$ slopes. **The row intercept and remaining trajectory still matter.** The [exact checks](binary_mask.py) compare equal-slope samples and test rank within each slope. A general bound by the number of slopes would require additional information.
* If the full approximation is built as $e\mathbf1+U\odot(Z-e\mathbf1)$ with the [binary upper mask](binary-mask.md), then $U=1$ on $S$. The restricted fit therefore uses only the rank of $Z$, even if the full matrix uses its entire $N/16$ budget. The same is true after any additional correction supported on known prefix exits. The best bound on the full delayed construction still uses linearly many base columns.

The old [late-exit criterion](../research/late.md) asks for few genuine late failures. Here even a free real low-rank prediction of them would suffice in the last regime. Neither is known. Signed rules and planted terminals that violate the internal dynamics at one low address are useful controls for a proposed construction. The lower comparison itself rests on the actual positive-shift predecessor and synchronization inputs.
