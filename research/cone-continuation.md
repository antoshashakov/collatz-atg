# Continuing a rare arrival, and removing premature cap crossings

[Two-clock estimate](arrival-kernel.md) · [First-exit construction](record-cap.md) · [Integer checks](../checks/cone_continuation.py) · [Data](../evidence/cone-continuation.json)

**Boundedness. Paper argument.** An atypical clock at any intermediate depth costs an exponentially small amount in the complete inverse sum at any later depth. This lets us replace the incoming part of a genuine first exit by a sum independent of the cap, with a power error at high caps. The same small origin can carry positive mass at all sufficiently large windows. That is the obstruction left by the construction.

Throughout $T(2x)=x$, $T(2x+1)=3x+2$, $S$ is the odd-to-odd map, $\gamma=\log_2 3$ and $\gamma<\kappa<2$. For the [stay estimate](record-cap.md) take $\kappa=317/200$. At a positive odd target $a$ use the [inverse gap notation](arrival-kernel.md#1-two-clocks)
$$
 P_i=g_1+\cdots+g_i,\quad U_i=P_i-\gamma i,\quad
 A_i=2^{-U_i},\quad V_i=\tfrac13\sum_{h=1}^i A_h,\quad z_i=(a-V_i)/A_i .
$$
Each $g_i\ge1$. A word is legal when every predecessor $z_i$ is an odd positive integer. Impose the cone $P_i\ge\kappa i$ at every prefix. For a set of words through depth $r$ let $M_r$ be the sum of $A_r$ over legal cone words in it. In particular $M_r(P_r=s)=J_r(a,s)$. The [arrival lemma](arrival-kernel.md) gives $M_r(1)\ll_\kappa1$ uniformly in $a,r$, and
$$
             0\le V_i\le C_\kappa=\frac{1}{3(2^{\kappa-\gamma}-1)} .
$$
$M_r$ need not restrict to $M_i$ at a shorter depth. An unrestricted continuation of $l$ more gaps can cost $2^l$.

## 1. A uniform continuation lemma

For $0\le i\le r$ let $E$ be any set of prefixes with **fixed** $P_i=t$. Then there exists $\alpha>0$ depending only on $\kappa$ such that
$$
                    \boxed{M_r(E)\ll_\kappa M_i(E)^\alpha .}       \tag{1}
$$
The right side is independent of $r$. If $M_i(E)\ge1$, use the bounded total. If $M_i(E)=0$ the assertion is immediate. Otherwise write $M_i(E)=2^{-R}$.

For each continuation choose the last minimum, over $0\le u\le r-i$, of $P_{i+u}-t-\kappa u$, at $u=l$. After position $i+l$ the remaining word belongs to the cone starting afresh. Its total conditional weight is bounded by the arrival lemma at $z_{i+l}$. For $l\le R/2$ allow every legal intermediate word. The total through those $l$ is $O(2^{-R}\sum_{l\le R/2}2^l)=O(2^{-R/2})$.

For $l>R/2$ put $n=i+l$, $s=P_n$. There are at most $1+\kappa l$ possible $s$, since $l\le s-t\le\kappa l$. **Every** final segment of $j\le l$ gaps has sum at most $\kappa j$. Read these gaps in forward order from $z_n$. For
$$
                 m=\min(l,\lfloor s-\gamma n\rfloor)
                         \ge(\kappa-\gamma)l-1
$$
the first $m$ shortcut departures include at least $m/\kappa$ odd departures. Complete an unfinished gap to see this, retaining the starting odd departure. Equality at a tie is allowed.

At fixed $a,n,s$, all possible $z_n$ lie in an interval of length $C_\kappa 2^{s-\gamma n}$. Distinct words give distinct integers, because the forward orbit determines the gaps. In a full interval of length $2^m$ the parity word is a bijection. Hence the contribution for this $n,s$, including the weight $2^{\gamma n-s}$, is
$$
             O_\kappa(2^{-\delta m}),\qquad
                    \delta=1-H_2(1/\kappa)>0 ,
$$
by the binomial tail. Sum first over $s$, then $l>R/2$. For example $\alpha=\delta(\kappa-\gamma)/4$ works. Keeping the first clock $t$ avoids a factor growing with the location $i$ of the bad event.

## 2. Exponential deviations anywhere on the path

For every fixed $\epsilon>0$ there is $c>0$ such that, uniformly in $a,r,i$ with $0\le i\le r$ and $B\ge0$,
$$
 \boxed{\displaystyle M_r(|P_i-2i|>\epsilon i+B)\ll_{\kappa,\epsilon} 2^{-c(i+B)}.}       \tag{2}
$$
The same bound with $i$ replaced by $i_0$ on the right holds for a violation at **any** $i_0\le i\le r$. It includes a sum over all final clocks. The power is not optimized.

For the lower tail take $q\in(\max(\kappa,2-\epsilon),2)$. At a minimum $h$ of $P_j-qj$ through $i$, we have $h\gg_{\kappa,\epsilon} i+B$ by $P_h\ge\kappa h$. All backward terminal gap sums there are at most $q$ times their length. At fixed $t=P_h$ read $m=\lfloor t-\gamma h\rfloor$ forward bits from $z_h$. Since $m\le t$, the first $m$ bits have at least $m/q$ odd departures. The previous interval count gives cost $O(2^{-c_1 h})$ at depth $h$. Apply (1), then sum over at most $O(h)$ clocks and over $h$.

For the upper tail take $2<q<2+\epsilon$. At a maximum $h$ of $P_j-qj$ through $i$, the clock $t=P_h$ satisfies $t-qh\ge (2+\epsilon-q)i+B$. All backward terminal sums at $h$ are at least $q$ times their length. Thus the first $m=\lfloor t-\gamma h\rfloor$ bits have **at most** $m/q+1$ odd departures. There can be one unfinished gap. Here $m\ge(1-\gamma/q)t-1$. At fixed $h,t$ the lower binomial tail gives $O(2^{-c_2 t})$. After (1) there are only $O(1+t)$ possible $h$ for this $t$. Summing the exponential tail proves (2).

In particular a diagonal event $\max_{j\le r}|P_j-2j|\ge u r$ for fixed $u>0$ has cost $O(2^{-c_u r})$. Use (2) with $\epsilon=u/3$ and $B=ur/3$. These estimates improve the inverse powers of $r$ in the earlier lemma to a power of $2^{-r}$ **for fixed linear deviations**, without any claim of such a rate for mixing of trits.

## 3. A cap-independent incoming sum

Let $X=2^k,\ N=X/32$. Write $w_X(x)$ for the number of cells at address $x=n+j$ divided by $XN$ in the usual Hankel rectangle. Thus $w_X\le 1/X$ and $X\le x<3X$ on its support. Put
$$
 \mathcal P_a(x)=\#\{(r,v,g_1,\ldots,g_r):\ v\ge0,\ x=2^v z_r,\ \text{legal cone at }a\}.
$$
Include $r=0$ and $z_0=a$. Use multiplicity even if a trajectory can later come back. All uses below have $a>2C_\kappa$, so each such term satisfies
$$
 \tfrac12 a2^{v+U_r}\le x\le a2^{v+U_r},
 \quad v+(\kappa-\gamma)r\le \log_2(6X/a),\quad
              w_X(x)\le 6\cdot 2^{-v}A_r/a                       \tag{3}
$$
on the support. The [strip sum (6)](arrival-kernel.md#5-precisely-the-summations-needed) gives
$$
                 D_X(a)=\sum_x w_X(x)\mathcal P_a(x)\ll 1/a .
$$
The finite sum $D_X(a)$ has no cap parameter, even in the definition of the paths it counts.

Let $\mathcal R_L(H)$ be the [strict odd records through first exit](record-cap.md#1-statement-and-construction) at $a\le H$, and $\tau_L$ the first shortcut time above $L$. For $\kappa=317/200$ we can take $2C_\kappa<30000$ by $\gamma<1.5849626$, $\ln2>0.69$ and $2^u-1\ge u\ln 2$. The [small integer check](../checks/cone_continuation.py) verifies a common finite cap for all starts through 30000. Thus all records meet the size restriction for sufficiently large $X$ and $L\ge3X$, unconditionally. This finite check avoids any premise about boundedness of an unspecified initial set.

Here and below $\Pr$ is the actual Hankel weight. For $L\ge X^2$ we obtain, with some absolute $c>0$,
$$
 \boxed{\displaystyle
 \Pr(\tau_L<\infty)=
 \sum_{a\in\mathcal R_L(H)}D_X(a)
                 + O(H^{-0.0691}+X^{-c}),\qquad 1\le H\le X .}     \tag{4}
$$
More precisely, if $b_L$ is the no-exit bit, the same right-hand error bounds
$$
 \sum_x w_X(x)\left|1-b_L(x)-\sum_{a\in\mathcal R_L(H)}\mathcal P_a(x)\right| .
$$
This gives a polynomial bound for replacing all incoming first-exit tests by the same columns of counts at every high cap. The approximation by these columns has no asserted low rank. The **rank-one** approximant is still the all-ones matrix, with free precision. The left side in (4) is its normalized squared error.

To prove this, every actual exit has one split at the last minimum of the score $317p_j-200j$ as in [the finite counting proof](record-cap.md#2-splitting-one-actual-trajectory). Conversely, any counted path to such a record which stays inside the cap up to the record is an actual split. Indeed the score at the record is no larger than at any earlier odd site by the cone. Between odd sites its minimum is at an endpoint, and the forward strict test handles all later dates through first exit. The split is unique. Discarding actual splits with $a>H$ costs $O(H^{-0.0691})$ by [the large-origin estimate](record-cap.md#3-discarding-the-larger-origins). For this power we use [the mixed Fourier estimate](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). With elementary counting use $0.05$.

We price the additional paths directly. For any fixed $\epsilon>0$, if $L\ge X^{1+\epsilon}$ and there is a premature crossing before $a$, some odd $z_i$ on the path satisfies $2z_i\ge L$. Hence
$$
          U_i-U_r\ge\epsilon k-O(1)
$$
by (3). Since $U_j=(2-\gamma)j+(P_j-2j)$ and $i\le r\ll k$, at some $j\le r$ the deviation $|P_j-2j|$ is at least $\epsilon k/3$ for large $k$. Formula (2), with its slope chosen small enough depending on $\epsilon,\kappa$, gives mass $O(2^{-c_1 k})$ at every final depth $r$. Sum (3) over $v$, over the $O(k)$ depths and over all $a\le6X$ using $\sum1/a=O(k)$. Polynomial factors in $k$ are absorbed by decreasing the power. This proves the error assertion. Multiplicities cause no loss in this argument.

There is also an **exact** check for duplicate claims. If one positive input has a claim at an odd record $b$ and a later one at $a$, the trajectory from $b$ must cross the cap before reaching $a$. Otherwise strictness from $b$ contradicts the cone ending at $a$. With $j$ gaps from $b$ to $a$,
$$
 b\ge(a/2)2^{(\kappa-\gamma)j},\qquad
 L<(b+1)(3/2)^j .
$$
The second bound follows by multiplying the state plus one by at most $3/2$ on each odd step, with no increase on the even steps. Therefore
$$
          b>\tfrac12 L^\rho a^{1-\rho},\qquad
                     \rho=(\kappa-\gamma)/(\kappa-1).             \tag{5}
$$
This includes two visits to the same record. Consequently for $H\le L^\rho/2$ the sum of the counts is a bit, bounded pointwise by the exit bit even without the premature crossing estimate. In this range its discrepancy in (4) is one-sided and costs only $O(H^{-0.0691})$.

## 4. The linear cap and a stronger upper

At every $L\ge3X$ let $P(x)=\mathbf1_{\tau_L(x)>k}$, and $\Lambda=\Pr(k<\tau_L<\infty)$. For $1\le H\le X$ the following estimates hold, with some $c'>0$:
$$
 \begin{aligned}
 \Lambda
  &= \sum_{a\in\mathcal R_L(H)}\sum_x w_X(x) P(x)\mathcal P_a(x)
                      + O(H^{-0.0691}+X^{-c'}),                  \tag{6}\\
 \Lambda
  &\ll C_L(H)+H^{-0.0691}+X^{-0.0345},
     \qquad C_L(H)=\sum_{a\in\mathcal R_L(H)}1/a .               \tag{7}
 \end{aligned}
$$
The explicit remainder in (7) improves the earlier $X^{-0.025}$. The small-record price is still needed. The same upper holds for the normalized squared error of the [integral rank-$N/16$ prefix approximation](late.md#2-an-actual-integral-approximation), by (2) there and $1-H_2(1/\gamma)>0.05$. This construction uses only the first $k$ shortcuts. Computing the extra counts in (6) can be done by following each input for $O(k)$ steps by (3) after identifying the records, with no additional long trajectory queries.

For (6), discard actual splits above $H$ as detailed below. In the added paths with $P(x)=1$, a premature exit must occur after $k$. The departure is an odd $z_i$ with
$$
       v+P_r-P_i\ge k,\qquad U_i-U_r\ge v-O(1).
$$
Thus $\gamma(r-i)\ge k-O(1)$, by adding the inequalities. This forces a deviation of order $k$ from slope two at $i$ or $r$. Apply (2) and (3) as before. This improves the control of the clocks by treating only cap crossings that the finite prefix has not already decided. The argument gives the analogous absolute error with the sum over $x$ outside.

For (7) use the [original split and its incoming cost](record-cap.md#2-splitting-one-actual-trajectory) $O(1/a)$, which needs no large-deviation error term. Put $h=\lfloor\log_2 a\rfloor,\ t=\tau_L(a)$. Long final pieces $t\ge\lfloor 5h/3\rfloor$ cost $O(C_L(H)+H^{-0.0691})$, with just the second term for $a>H$. For short pieces $h>0.505k$ for large $k$ by $L<(a+1)(3/2)^t$. Split the short pieces into four ranges.

1. If $t\ge h$ and $h\ge0.69k$, the first $h$ bits give a binomial cost $O(2^{-h(1-H_2(1/\kappa))})$ after weighting by $1/a$. The exponent in $k$ exceeds $0.69\cdot0.05003>0.0345$.
2. If $t\ge h$ and $h<0.69k$, the short piece has too little time for slow initial growth. On the first $h$ steps $T^h a+1\ll 3^{p_h(a)}$ by the uniform product bound on simple paths and $a<2^{h+1}$. Even taking only odd departures thereafter, $\gamma p_h(a)\ge k-(\gamma-1)2h/3-O(1)$. Thus $p_h(a)>2h/3$ for large $k$. Now $0.505(1-H_2(2/3))>0.0345$.
3. If $t<h$ and $h\le0.9654 k$, the [maximum inequality](record-cap.md#4-short-final-pieces-at-a-linear-cap) on the first $h$ bits costs $O(2^h/X)$ for this band. Its sum here is $O(X^{-0.0346})$.
4. If $t<h$ and $h>0.9654 k$, the original cell has $T^k x\gg 2^{h-(1-\gamma/\kappa)k}$. Indeed before the split the inverse cone and uniform product bound give $T^k x\gg a$, and after the split strictness gives the indicated loss. The path through $k$ is simple since the actual exit is later. Hence $\gamma p_k(x)\ge 0.9652 k$ for large $k$ by the same product bound and $x<3X$. Reading $k$ bits **at the original input**, the cost is $O(X^{-(1-H_2(0.9652/\gamma))})$ with exponent greater than $0.0345$.

The strict numerical margins absorb the number of bands, at most $O(k)$ since $a\ll X$. These estimates prove both (7) and the bound used to discard $a>H$ in (6).

### 4.1. Clipping and removing multiples of three

Set $I_H(x)=\min(1,\sum_{a\in\mathcal R_L(H)}\mathcal P_a(x))$. A counted path necessarily exits at some date, possibly before it gets to $a$. Hence $I_H(x)\le1-b_L(x)$ **pointwise**. It detects every true exit with split at most $H$. In (4) replace the linear count by this clipped bit inside the sum over $x$ and the error becomes one-sided $O(H^{-0.0691})$. In (6) use $P(x)I_H(x)$ and the one-sided error becomes $O(H^{-0.0691}+X^{-0.0345})$. No rank saving is asserted for the clipped bit itself. The continuation estimate is useful when the linear sum with no clipping is needed.

Write $C_L^\times(H)$ for the price restricted to $3\nmid a$. Both (7) and the [high-cap upper](record-cap.md#1-statement-and-construction) hold with $C_L^\times(H)$ in place of $C_L(H)$. For $3\mid a$ there is no odd predecessor, so all inputs have form $2^v a$. At most two such inputs lie in $[X,3X)$ for each $a$. The long pieces in all bands through $O(X)$ have $O(X^{0.93088})$ possible origins in total, by the mixed count, and every address costs at most $1/X$. This is absorbed by $H^{-0.0691}$. The short pieces have already been charged. The [converse estimate](two-ended.md) prices every small unit on the actual late cells.

## 5. Remaining inference

We need $C_L(H)\to0$ along unbounded $k,H$ with $H\le X,\ L\ge3X$. By (7) this gives the [formal implication to noDivergentOrbit](../lean/ATG/LateStay.lean). Alternatively, (6) leaves the task of controlling a fixed nonnegative array of incoming counts with a prefix mask against the actual finite record list. A fixed escaping record does not disappear by allowing longer incoming paths. The exponential estimates cover atypical inverse histories only. They do not imply a power bound for the total error.

The prior inputs include [the conic split](https://principia-math.com/api/ws/files/eeef1ac29fdc739c7cabc65c6be8e908#page=3) and [mixed Fourier moments](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-47764ec960). Mali's index searches on inverse cones, renewal and preimages also pointed to [one-clock ray measurement](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1af53870fc). The fixed-prefix continuation estimate and its use for actual finite first exits are paper arguments for independent review.

## 6. Replay

The exact checks include 7,256 continuation cuts at slope $317/200$ and 7,531 at slope $5/3$, of which 251 involve a tie. The four lower bounds for the exponents in §4, rounded down in units of $10^{-7}$, are $345227,412606,346000,345411$. Every start through 150,000 reaches 1, and the maximum shortcut state through that visit is 1,399,161,680.

At $X=1024,L=3072$ the actual address $1033$ first exits at time $19$. Its visits to $415$ at time $14$ and $47$ at time $33$ are both counted by the unrestricted test. Both records lie below $X$. Thus even the late-cell prefix rule cannot make an unrestricted **sum** an exact identity. At $X=4096,L=12288$ address $4127$ has three claims if the list extends to $L$. The controls with additions $-1$ and $+5$ also exhibit duplicates. Sending 4 directly outside the box at $X=512,L=1536$ leaves 3,214 cells with no odd split. These examples test the hypotheses of the calculation. They give no estimate of its asymptotic constants.
