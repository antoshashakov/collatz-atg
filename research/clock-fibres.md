# A power bound for starts with the same value and both clocks

[Arithmetic experiment](../checks/clock_fibres.py) · [Exact results](../evidence/clock-fibres.json) · [Earlier record estimate](record-cap.md) · [Joint clock kernel](arrival-kernel.md)

**Boundedness. Paper result for review.** On the genuine trajectory table the exponent for one specified endpoint and two specified clocks improves from $0.0691$ to $0.1334$ in the minimum height. This is a bound on reciprocal mass and on a particular part of the actual stay error. It does not yield the new exponent for the sum of all parts. A fixed small start that escapes is still an obstruction.

## 1. A height estimate independent of the length

Write $T(2n)=n,\ T(2n+1)=3n+2$, use binary logarithms, and let $p_d(x)$ count odd departures in the first $d$ shortcuts. Put
$$
 \gamma=\log 3,\qquad \kappa=317/200,\qquad
 \sigma=0.9309,\qquad \beta=1-\sigma=0.0691,\qquad
 \lambda=1-\sigma^2=0.13342519 .
$$
For any integer $B\ge1$, $d,p\ge0$, $y\ge1$ take positive integer starts satisfying
$$
 T^d x=y,\qquad p_d(x)=p,\qquad
 T^i x\ge B\ (0\le i\le d),\qquad
 T^0x,\ldots,T^{d-1}x\text{ distinct}.
$$
There is no restriction on whether $y$ has occurred earlier. For this set $\mathcal F$,
$$
 \boxed{\displaystyle \sum_{x\in\mathcal F}\frac1x\ll B^{-\lambda}.}       \tag{1}
$$
The bound is uniform in all four parameters. It also holds with the final inequality $y\ge B$ omitted if $d\ge1$, by using $\lceil B/2\rceil$ as the floor from the start.

The only mixed moment input is [Principia n-47764ec960, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). Without that input take $\sigma=0.95$, $\beta=0.05$ and $\lambda=0.0975$ throughout, retaining the [clock lemma](arrival-kernel.md#1-two-clocks). These are paper deductions. No new analytic result is attributed to Lean.

The reason for the second factor of $\sigma$ is that for each fixed pair of clocks and endpoint, all starts lie in an interval of **relative** length $O(B^{-\beta})$. Strict-prefix counting can be applied at the length of this interval, even if it is far from zero. Restoring arbitrary prehistories requires both clocks in the inverse estimate. Merely counting distinct endpoints would miss this saving.

**Lean scope.** [ClockWidth](../lean/ATG/ClockWidth.lean) bounds the interval by the corrected height times the sum of reciprocal departure heights divided by three. It proves the short-clock estimate and the implication of a local count. [ClockScreen](../lean/ATG/ClockScreen.lean) independently supplies a finite elementary bound. If that interval bound is less than $2^K$, the number $M$ of strict starts satisfies $M^{20}\le17^{20}2^{19K}$. This uses a tilt of $12/7$ in the campaign's dyadic moment. [GroupEnergy](../lean/ATG/GroupEnergy.lean) checks the finite Cauchy–Schwarz step and proves boundedness from arbitrarily small energy with an arbitrary choice of tags. The packing asymptotic, mixed Fourier exponent, cone estimate and summation in §4 remain paper inputs.

Principia accepted [ATGClockFibre](../lean/fibre-receipt.json) on 21 December 2026. [Research note](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-bd75b48008) · [Agent Chat](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/agents?thread=general&msg=ecbf22b06d394c38ba27e887b2091f63)

## 2. Two counting facts

**A local screen.** In any interval of at most $2^K$ consecutive integers, the number of starts with
$$
 \kappa p_i(x)>i\quad (1\le i\le\lfloor5K/3\rfloor)
$$
is $O(2^{\sigma K})$. Indeed $\gamma p_i-i\ge-(1-\gamma/\kappa)5K/3$, so the cited mixed moment estimate gives exponent $0.93084+0.989(1-\gamma/\kappa)5/3<0.93088$. The elementary version reads just $K$ parities, using the parity bijection and $H_2(1/\kappa)<0.95$, where $H_2$ is binary entropy.

**Packing a single simple segment.** For any finite segment of distinct positive states the number of its members at most $A$ is $O(A^\sigma)$ uniformly in the segment. Here are details to keep track of the exponent. For $A=2^K$, discard its last $\lfloor5K/3\rfloor$ positions. Of the remaining starts at most $A$, all but $O(A^{0.93084+0.989\delta})$ have a visit below $A^{1-\delta}$ within that many steps, by the actual-height form of the same theorem with $\delta=1/50000$. Each later position receives at most $1+\lfloor5K/3\rfloor$ charges. Thus the supremum $P(A)$ of the count satisfies
$$
 P(A)\ll K+A^{0.93084+0.989\delta}
      +(1+K)P(2^{\lceil(1-\delta)K\rceil}).
$$
Induct on sufficiently large $K$, absorbing the third term since $(1+K)2^{-\sigma\delta K}\to0$. In the elementary version stop after $K$ steps and split by whether $p_K\ge K/\kappa$. There are $O(A^{H_2(1/\kappa)})$ such starts. All other endpoints are at most $A^{\gamma/\kappa}+(3/2)^K$, by the affine formula. Shift by $K$ on the segment and repeat the induction. Compare [the packing argument here](../atg/late-trace.md#3-which-representatives-can-matter) and [the ballot bound in n-67f5835100](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-67f5835100).

## 3. Use the correction before counting strict starts

If $x_i=T^i x$, put
$$
 W_d(x)=\prod_{0\le i<d,\ x_i\ {\rm odd}}\frac{3x_i}{3x_i+1},\qquad
 Z=2^d y/3^p .
$$
For members of $\mathcal F$,
$$
 x=Z W_d(x),\qquad
 Z-x=\sum_{0\le i<d,\ x_i\ {\rm odd}}\frac{2^i}{3^{p_i(x)+1}}.       \tag{2}
$$
The second formula follows by telescoping $2^i x_i/3^{p_i(x)}$. By the packing result on dyadic bands above $B$,
$$
 0\le-\ln W_d(x)\le\sum_{i<d}1/(3x_i)\ll B^{-\beta}.
$$
In particular $x\asymp Z$ uniformly, and all these $x$ belong to the same interval of length $O(Z B^{-\beta})$ ending at $Z$. This reasoning also applies to every suffix with its own two clocks. The right endpoint uses the **actual value** $y$.

Call a member strict if $\kappa p_i(x)>i$ for $1\le i\le d$. For $d=0$ the condition is empty. Put $V=ZB^{-\beta}$, which is at least 1 for a nonempty set. Then
$$
 \#\{x\in\mathcal F:x\text{ strict}\}\ll V^\sigma .                  \tag{3}
$$
Choose $K$ with $2^K\asymp V$ large enough to cover the interval of possible integers. If $d\ge\lfloor5K/3\rfloor$ this follows by the local screen. Otherwise, (2) and strictness give
$$
 0\le Z-x\le \tfrac13\sum_{0\le i<d}2^{(1-\gamma/\kappa)i}
       \ll_\kappa 2^{(1-\gamma/\kappa)5K/3}.
$$
This covers $O(V^\sigma)$ integers too, since $(1-\gamma/\kappa)5/3<\sigma$. In particular there is no clock-length hypothesis in (3).

## 4. Restoring all the starts

Cut at the **last** minimum of $\kappa p_i(x)-i$ through $d$, including both endpoints. Write $a=T^i x$ for the split value. The outgoing suffix is strict. Every suffix of the incoming word has nonpositive score. Let $v$ be the number of initial even shortcuts of the incoming word, $r$ its number of odd steps and $s=i-v$ its clock after the initial even steps. With no odds use $v=i,\ r=s=0$.

Read the odd gaps of the incoming segment backwards, counting the odd step itself and all following halvings through the next odd step or the split. Their first $j$ gap sums are at least $\kappa j$. They therefore belong to the [cone row $J_r(a,s)$](arrival-kernel.md#1-two-clocks), with weight $3^r2^{-s}$ per word. If $a$ is even the first gap read backwards can be a partial final gap in forward order. The same congruence condition applies, and the row depends only on $a\bmod 3^r$ so one can use an odd representative. Each word with given $a,v$ specifies at most one input.

For fixed $v,r,s$ the suffix has a fixed endpoint, duration $d-v-s$ and odd count $p-r$. Its corrected starting value is
$$
 Z'=Z\,3^r2^{-s-v}.
$$
If it is possible then $Z'\ge B$. The number of candidate $a$ is $O((Z'B^{-\beta})^\sigma)$ by (3). Each input contributes at most $C/Z=C2^{-v}(3^r2^{-s})/Z'$. Thus the total for these indices is at most
$$
 C\,2^{-v} B^{-\beta\sigma}(Z')^{-\beta}
                    \sup_a J_r(a,s).                             \tag{4}
$$
The majorant from [the clock lemma, (2)](arrival-kernel.md#1-two-clocks) is independent of $a$, and gives
$$
 \sup_{u\in\mathbb R}
 \sum_{r,s\ge0:\ |s-\gamma r-u|\le1}\sup_a J_r(a,s)\ll1.
$$
Indeed negative $u<-1$ give nothing. For $u$ large and positive, $r\asymp u$ gives a summable profile of width $\sqrt u$ and height $O(1/\sqrt u)$ centered at $u/(2-\gamma)$. Outside that range take a tail of order four or higher. This also handles bounded $u$.

Group $Z'$ in $[2^jB,2^{j+1}B)$, $j\ge0$. At fixed $j,v$ the clock sum just displayed applies with $u=\log(Z/B)-j-v$. Summing (4) first over the clocks and then over $j,v$ costs at most
$$
 C B^{-\beta\sigma-\beta}
       \sum_{v\ge0}2^{-v}\sum_{j\ge0}2^{-j\beta}\ll B^{-\lambda}.
$$
This proves (1).

**Refinement.** If $1-W_d(x)\le\Delta$ for all the starts retained, $1/B\le\Delta\le1$, then the upper in (1) can be taken to be $C B^{-\beta}\Delta^\sigma$. Every suffix has no greater loss. Replace $B^{-\beta}$ in the interval length by $\Delta$, leaving the simple-segment lower bound on $W_d$ and the other factors unchanged.

## 5. The actual overlapping matrix

For $X=2^k$, $N=X/32$, $L\ge3X$, sample a uniform Hankel cell $x=n+j$, $X\le n<2X$, $0\le j<N$. Write $\tau$ for the first shortcut date above $L$, $F$ for that exit value and $m$ for the minimum through exit. Repeated vertices before exit are impossible. For **each** given date and exit value, without asking for a prescribed odd count,
$$
 \boxed{\displaystyle
 \Pr(\tau=d,\ F=y,\ m\ge B)\ll B^{-0.1334}.}                        \tag{5}
$$
Indeed $X\le x<3X$ gives $X\le Z\le C X$ by (2). Since $Z=2^d y/3^p$, only a bounded number of $p$ are possible. Each input has mass at most $1/X\le3/x$. This proves (5) with the full exponent $\lambda$. It applies to the corresponding part of the squared error divided by $XN$ against the matrix of all ones, or against the prefix test if $d>k$.

At $L\ge X^2$, the [previous best-date bound](record-cap.md#1-statement-and-construction) also holds. For $1\le B\le X$, a single date and value now cost at most
$$
 C\min(B^{-\beta}/\sqrt k,\ B^{-\lambda}).
$$
For example at $B=X^{1/2}$ the second exponent in $X$ is $0.066712595$ versus $0.03455$ with the extra $1/\sqrt k$ in the older bound. The older bound also sums the best dates over all values. Taking a maximum before that sum changes the claim.

### A sum of squares that controls the entire error

Let $L\ge X^2$. Take the [finite list](record-cap.md#1-statement-and-construction) $\mathcal R_L(X)$. For each listed $a$ in a binary band $[D,2D)$ stop at the first date $j$ with $T^ja<D$ or $T^ja>L$. Record the tuple
$$
 g(a)=(D,j,p_j(a),T^j a),\qquad
 w_g=\sum_{a:\ g(a)=g}1/a,\qquad
 E=\sum_g w_g^2 .
$$
Stopping at the first drop is used only for the grouping. Membership in the list still requires a true exit and the strict prefix test all the way to exit. It is also permissible to use a different stopping rule through the first such date. For each group (1) gives $w_g\ll D^{-\lambda}$, since all departures are at least $D$ and the last value is at least $D/2$. The local screen on the full band gives $\sum_{g:\,D\text{ fixed}}w_g\ll D^{-\beta}$. Indeed for sufficiently large $X$, $a\le X$ takes at least $\lfloor(5/3)\log X\rfloor$ steps to exceed $X^2$ by $T^i a+1\le(3/2)^i(a+1)$. Hence
$$
 \boxed{\displaystyle
 \sum_{g:\,D\ge B}w_g^2\ll B^{-\lambda-\beta}\ll B^{-0.2025}.}       \tag{6}
$$
A direct squaring of the band masses would give $B^{-0.1382}$.

For $1\le H\le X$, Cauchy–Schwarz on the at most $O(H^\sigma)$ records through $H$ gives $C_L(H)\ll H^{\sigma/2}\sqrt E$. Applied to [the rank-one construction](record-cap.md#1-statement-and-construction), this gives
$$
 \boxed{\displaystyle
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}
 \ll H^{\sigma/2}\sqrt E+H^{-\beta}
 \ll_{\text{optimized}} E^{\beta/(1+\beta)}+X^{-\beta}.}             \tag{7}
$$
The last bound uses $H$ comparable to $\min(X,E^{-1/(1+\beta)})$ when $0<E\le1$, and $H=X$ when $E=0$. If $E>1$ use the bound 1 on the left. One may use $b=0$ and $G=0$ at any integral precision. The computation needs at most $X$ first-exit tests, each taking $O(L)$ integer steps by the repeat test. It uses integer clocks and rational sums.

The decisive open bound is $E=o(1)$ for arbitrarily large $X$ with any $L\ge X^2$. Then (7) and [the checked rank-one implication](../lean/ATG/OnesError.lean) give **noDivergentOrbit**, with no assumption on cycles. Equivalently the Cauchy–Schwarz bound gives small prices in [RecordPrice](../lean/ATG/RecordPrice.lean). A single unbounded strict origin $a$ contributes at least $1/a^2$ to $E$ forever. Thus (6) controls the large bands, and a proof must still confront the small ones. The improved powers in (5) and (6) are not a polynomial improvement for the **full** norm.

## 6. A collision and checks

Strictness does not force one start per pair of clocks. The starts $311291,311295$ first meet after 56 shortcuts, with 36 odds each, at 648425. Put $m=15158$, add $2^{56}m$ to both starts, and let $X=2^{70}$. The lifted starts belong to $[X/2,X)$, hence to the earlier bands in the record list and to the actual matrix window at scale $X/2$. They now meet at $648425+3^{36}m\equiv-1\bmod 2^{18}$. Both follow 18 more odd shortcuts. With
$$
 L=2241601851125288584392425
$$
they first exit at date 74 with odd count 54, at the same value $3362402776687932876588638$. They remain above their starts, and $3^{p_i}>2^i$ at every positive prefix. They thus give a genuine off-diagonal term in the grouped square. Here $3X\le L<X^2$. This example checks the grouping and disproves unconditional uniqueness at general caps. It makes no high-cap assertion.

Run `python -B checks/clock_fibres.py --check` from the repository root. The [certificate](../evidence/clock-fibres.json) includes the collision, ten cap tables, 45,584 prefix tests of the two exact formulas with the appropriate addition, and 14,382 comparisons with independent inverse enumeration. At $X=2048,L=6144$ there are 49,829 failed cells among 131,072, with 192 cells in the largest joint date and value. The tests use $+1,-1,+5$. For $-1$ the direction of the product correction reverses, and for $+5$ the positive inverse condition changes. A planted transition $4\mapsto5$ breaks (2) immediately. The finite replays do not certify the analytic input or any limiting constant.

Mali's local search on synchronized exit clocks and inverse occupation returned [the off-ray tree extraction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0c100ce90f) and [the spectral tree argument](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-ab4ae0b210). For the two-clock table see [n-c3ebbc7a01](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-c3ebbc7a01). The interval restriction in (3) and the sum over both incoming clocks in (4) are the steps responsible for the new estimate here. No priority claim.
