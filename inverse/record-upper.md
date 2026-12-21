# A power bound on the heavy part of a trit row

**Paper upper, boundedness only.** This estimates the [single-row return test](shell-return.md) itself. It gives a power saving on the entire contribution from large record origins, with no dependence on trit depth. The remaining origins are required to pass a strict division-clock test at **every** prefix until reaching the indicated interval. A fixed origin satisfying that restriction for all time is still a genuine obstruction.

The splitting at a clock maximum, the uniform cone estimate and the counting of large record origins at a fixed target are due to [Principia n-80477cea9b](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-80477cea9b), [*Every root of the ternary Syracuse law*, Lemma 2, (6)–(8), (11) and (14)](https://principia-math.com/api/ws/files/eeef1ac29fdc739c7cabc65c6be8e908#page=3). The key change for this application is to sum over **all** positive targets in a moving interval without a factor equal to the number of targets. The return prices are essential here. We also bound the entropy deficit of the interpolated row from above.

## 1. The upper

Let $Sx=(3x+1)/2^{e(x)}$ on positive odds, $e(x)=v_2(3x+1)$, $E_j(a)=\sum_{i<j}e(S^i a)$ and $W_j(a)=\prod_{i<j}3S^i a/(3S^i a+1)$. Use the original geometric trit density $\rho_n$ and write
$$
 \gamma=\log_2 3,\qquad \beta=1/\gamma,\qquad
 \gamma<\kappa<2,\qquad \delta_\kappa=1-H_2(1/\kappa)>0
$$
with $H_2$ the binary entropy in bits. Thus $\delta_\kappa$ can be arbitrarily close to $0.05004447\ldots$ from below. For the fixed rational $\kappa=8/5$ it exceeds $0.0455$.

Set $\mathcal J=[Y,3Y/2)\cap(2\mathbb Z+1)$, $u(y)=\min(n,g_Y(y))/n$ where $g_Y$ is the first positive odd return time to $\mathcal J$. Use the [heavy test with threshold $\sqrt Y$](shell-return.md)
$$
 B(Y,n)=\sum_{y\in\mathcal J,\ \rho_n(y)\ge\sqrt Y}
   u(y)\frac{\rho_n(y)}{y}.
$$
Define $\mathcal D_\kappa$ to consist of odd $a\ge1$ such that every initial segment of the first $\lfloor\log_2 a\rfloor$ shortcut parities has strictly more than its length divided by $\kappa$ odd departures. Only nonempty segments are tested. The following quantity is finite for each $H$,
$$
 F(H)=\sum_{\substack{a\le H\\a\in\mathcal D_\kappa}}\frac1a
 \sum_{\substack{1\le j\le n,\ S^j a\in\mathcal J\\
             E_i(a)<\kappa i\ (1\le i\le j)\\
             2^{E_j(a)}>a}}
         W_j(a)u(S^j a).
$$
Its dependence on $Y,n,\kappa$ is understood. It uses the forward dynamics only until a failed prefix or the time cutoff, plus the return tests.

Uniformly for every $n\ge1$, sufficiently large $Y$ and any $H\ge2$,
$$
 \boxed{\quad
 B(Y,n)\ll_\kappa F(H)+ H^{-\delta_\kappa}.
 \quad}\tag{1}
$$
For example all origins beyond $Y^{1/2}$ together contribute $O_\kappa(Y^{-\delta_\kappa/2})$ to this bound. No polylogarithmic remainder is needed to pass from the trit row to (1). The portion on the right with any fixed bounded family of origins vanishes once their orbits are known to be bounded and $Y$ exceeds all their visited values.

For $\pi$ the normalized interpolation of the two trit rows from [the entropy test, (15)](shell-return.md#5-an-ordinary-mean-and-a-shannon-entropy-test), at $n\ge Y^{0.96}$ we obtain
$$
 \boxed{\quad
 \ln|\mathcal J|-\mathcal H(\pi)
 \ll_\kappa 1+\ln Y\left(F(H)+H^{-\delta_\kappa}\right).
 \quad}\tag{2}
$$
In particular all terms except the explicitly retained ones cost $O_\kappa(1)$ in this entropy upper if $H\ge(\ln Y)^{1/\delta_\kappa}$. The ordinary part costs a constant even with no change of the cutoff. The argument gives no sublinear bound on the entropy loss from the retained terms.

For $k\ge n\ge Y^{0.96}$ and $L\ge3\cdot2^k$, [the finite shell bound (2)](shell-return.md) therefore gives
$$
 \Lambda_{k,L}\ll_{\kappa,A}F(H)+H^{-\delta_\kappa}+(\ln Y)^{-A}
 \qquad(A>0).
$$
The desired upper is $F(H)\to0$ along one sequence with $H,Y\to\infty$ in this range. This is sufficient by [the checked late-exit implication](../lean/ATG/LateStay.lean). The main estimates (1)–(2) concern the heavy portion and entropy of the original, unmodified trit test, even at depths different from those used in the proof of the cap estimate.

## 2. The cone input

For an inverse word with gaps $G_i\ge1$, cumulative gaps $P_i$ and length $l$, write
$$
 V_l=\sum_{i=1}^l3^{i-1}2^{-P_i},
 \qquad A_l=3^l2^{-P_l}.
$$
Legality at $y$ means $y\equiv V_l\bmod 3^l$. At a positive odd $y$ it is equivalent to $z=(y-V_l)/A_l$ being the corresponding positive odd predecessor. The cone sum $J_l(y)$ is the sum of $A_l$ over these words with $P_i\ge\kappa i$ for every prefix, and $J_0=1$.

We use the uniform estimate $\sup_{l,y}J_l(y)<\infty$ for positive odd $y$. Here is a derivation of just the part of [Lemma 2](https://principia-math.com/api/ws/files/eeef1ac29fdc739c7cabc65c6be8e908#page=3) needed below. For unrestricted words, with norms taken over one trit period under the uniform probability,
$$
 \|\rho_{l+1}-\rho_l\|_1\ll_D(1+l)^{-D},\qquad
 \|\rho_l\|_2\ll (1+l)^2 .
 \tag{3}
$$
The first bound is [Tao, Proposition 1.14](https://arxiv.org/pdf/1909.03562#page=11). For the second, omit $P_l>10l$ at exponentially small supremum cost since $\mathbb E(5/3)^{P_l}=5^l$ for fair geometric gaps. At fixed $l,P_l$ the numerators $2^{P_l}V_l$ are distinct. Remove the last term $3^{l-1}$ and take the binary valuation of the remainder to recover the penultimate gap total, then repeat. At one legal target the $V_l$ are therefore spaced by at least $A_l$, since $z$ is integral. On a bin $K\le V_l<2K$ with $K\ge1$ one has $A_l\le3V_l$. The bin has supremum cost $O(lK)$ by spacing and summation over the clocks, and mean cost at most $l/(3K)$ since $\mathbb E V_l=l/3$. Handle $V_l<1$ by the same supremum argument with $K=1$. Summing $O(1+l)$ bins up to $(3/2)^l$ gives (3). Interpolation on adjacent differences also gives
$$
 \sup_l\|\rho_l\|_p<\infty\qquad(1\le p<2).
 \tag{4}
$$

Fix $\gamma/\kappa<\lambda<1$ and split at $l=\lceil\lambda N\rceil$. Keeping the cone only to $l$ gives a free continuation with weight $\rho_{N-l}(z)$ at depth $N$, or $\rho_{N+1-l}(z)$ at depth $N+1$. The difference costs $O_{\kappa,D}((1+N)^{-D})$ uniformly. Indeed $V_l$ is bounded by a constant depending only on $\kappa$ on this cone. At fixed clock and a prescribed residue of $z$ modulo $3^{N+1-l}$ the spacing improves to $3^{N+1-l}A_l$, which is at most $3^{N+1}2^{-\kappa l}=o(1)$. Thus the pushed density at that resolution is $O_\kappa(1+l)$ after summing the clocks through $10l$. Larger clocks cost exponentially little even after the crude bound $\sup\rho_d\le2^d$, which follows by summing one inverse gap at a time. Apply (3).

It remains to check that enforcing the cone beyond $l$ changes either total by exponentially little. At first failure $i>l$ we have $\kappa i-O(1)\le P_i<\kappa i$ and $V_i=O_\kappa(1)$. Every suffix of $j$ gaps has total strictly below $\kappa j$. Thus the ordinary shortcut path **forward** from the precursor $z$ has odd count strictly exceeding length divided by $\kappa$ in every nonempty prefix up to $P_i$. To check an incomplete gap, extend the prefix through the last halving of that gap. The odd count is unchanged. Now $m=\lfloor P_i-\gamma i\rfloor$ is positive and linear in $i$. The possible $z$ lie in an interval of length $O_\kappa(1/A_i)=O_\kappa(2^m)$. Their first $m$ parities are determined bijectively by the binary residue, so only $O_\kappa(2^{m(1-\delta_\kappa)})$ survive the count. The weight of the failing prefixes is exponentially small. Their push to the needed residual trit resolution has bounded density by the same spacing argument, now with $O(1)$ clocks. Cauchy–Schwarz with (3) pays for every continuation. Summing over $i$ proves the asserted small change. This gives summable differences of the cone sums uniformly in the target and proves the required bound.

## 3. Short records give no large spike

Split an inverse word at the **first** maximum of $\kappa j-P_j$ for $0\le j\le n$. The remaining word satisfies the cone restriction. The initial word read forward from its precursor $a$ has gap totals $E_i(a)<\kappa i$ at all positive prefixes. This is an exact disjoint split and gives
$$
 \rho_n(y)=
 \sum_{\substack{0\le j\le n,\ S^j a=y\\ E_i(a)<\kappa i\ (1\le i\le j)}}
     \frac{y W_j(a)}a\, J_{n-j}(a)
      =U_n(y)+V_n^*(y).
 \tag{5}
$$
Here $U_n$ keeps the short records $2^{E_j(a)}\le a$, including $j=0$, and $V_n^*$ keeps the rest. The displayed multiplier is exactly $3^j/2^{E_j(a)}$. This uses the cone formula in the source cited above with ordinary positive endpoints.

For a short record, positivity in $y=V_j+A_j a$ gives $3^j\le y$. At any fixed length $j$, total gap $t$ and target $y$, legal offsets $V_j$ are spaced by at least $3^j/2^t$. The offset interval has length at most $(3/2)^j$, which is also an upper on the spacing parameter $3^j/2^t$. Hence the sum of the multipliers over such words is at most $2(3/2)^j$. There are $O(1+j)$ clocks since $t<\kappa j$ for $j>0$. With the cone bound,
$$
 \boxed{\qquad
 U_n(y)\ll_\kappa (1+\ln y)y^{1-\beta}\qquad(y>0\text{ odd}).
 \qquad}\tag{6}
$$
Since $1-\beta<0.37$, at every heavy entry in $\mathcal J$ the ratio $U_n(y)/\rho_n(y)$ is $O_\kappa((1+\ln Y)Y^{1/2-\beta})$. This is the pointwise saving that allows the short part to be absorbed without an additive error in (1).

For entropy one needs an average bound with a constant. In fact
$$
 \boxed{\qquad
 \frac1{|\mathcal J|}\sum_{y\in\mathcal J} U_n(y)^p\ll_{\kappa,p}1
 \qquad(1\le p<2).
 \qquad}\tag{7}
$$
At each $j\le\log_3(3Y/2)$ drop the short restriction and replace $J_{n-j}$ by its supremum. What remains, apart from this constant, is the total weight of length-$j$ record words at the target. The resulting function is periodic modulo $3^j$, bounded pointwise by $\rho_j$, and has mean over a period at most $\Pr(P_j<\kappa j)$ for $j>0$. This probability is exponentially small by the geometric large-deviation bound, since $\mathbb E G_i=2$. The interval of odd integers samples complete or partial periods, and $3^j/|\mathcal J|$ is bounded. Thus the first norm on that interval is exponentially small and the second norm grows at worst polynomially by (3). Interpolate to every $p<2$ and sum over $j$. This proves (7).

## 4. Summing all large origins without paying for the targets

For every term of $V_n^*$ the forward prefix restriction extends past all $\lfloor\log_2 a\rfloor$ required parities. The incomplete-gap observation in §2 puts $a$ in $\mathcal D_\kappa$. By binary parity lifting and the binomial tail in each octave,
$$
 \sum_{a>H,\ a\in\mathcal D_\kappa}\frac1a\ll_\kappa H^{-\delta_\kappa}.
 \tag{8}
$$
For any fixed $a$, on any orbit, [the return accounting (11)](shell-return.md#3-return-gaps-on-a-single-row) gives
$$
 \sum_{j\le n,\ S^j a\in\mathcal J}u(S^j a)\le 2.
$$
The gaps up to the last visit telescope and its own price is at most one. Consequently (5), $0<W_j\le1$ and the cone bound give
$$
 \boxed{\quad
 \sum_{y\in\mathcal J} \frac{u(y)}y V_n^*(y)
 \ll_\kappa F(H)+H^{-\delta_\kappa}.
 \quad}\tag{9}
$$
This controls even the light entries of the long-record sum. Absorb $U_n$ at the heavy entries by (6), proving (1). The same proof works at any fixed threshold $Y^\theta$ with $\theta>1-\beta$.

For (2) set $b=\lfloor\sqrt{\log_2Y}\rfloor$ and write the interpolated weight as $v=v_0+v_1$ with
$$
 v_0=(1-u)\rho_b+uU_n,\qquad v_1=uV_n^*.
$$
The total of $v$ is comparable to $Y$ by [the shell identity (16)](shell-return.md#5-an-ordinary-mean-and-a-shannon-entropy-test). By (4) and (7), $\sum v_0^p=O_{\kappa,p}(Y)$ for any fixed $1<p<2$. Thus $\sum v_0\ln_+v_0=O_\kappa(Y)$ where $\ln_+ z=\max(\ln z,0)$ and zero masses contribute zero. By (9), $\sum v_1\ll_\kappa Y(F(H)+H^{-\delta_\kappa})$. Also $\max v_1=O(Y)$ by its total mass. Put $Z=\sum v$, $\pi=v/Z$. The elementary bound $(u+v)\ln(u+v)\le u\ln u+v\ln v+(u+v)\ln 2$ gives
$$
 \ln|\mathcal J|-\mathcal H(\pi)
 =\ln(|\mathcal J|/Z)+Z^{-1}\sum_y v(y)\ln v(y)
 \ll_\kappa 1+\ln Y\,(F(H)+H^{-\delta_\kappa}).
$$
As a result the ordinary record contribution and the entire tail in (8) can be priced directly in entropy, with no information about convergence of low trajectories.

### 4.1. Extending the short part through five thirds of the available bits

There is a stronger version of (1)–(2), conditional on [Principia n-47764ec960, *Mixed Fourier moments*, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). The theorem estimates **all prefix multipliers** on an interval of $2^h$ integers over $\lfloor 5h/3\rfloor$ steps. Its onset is ineffective. We still use the same threshold $\sqrt Y$ in $B(Y,n)$. Take
$$
 \lambda=5/3,\qquad \kappa=317/200=1.585.
$$
In $F(H)$ extend the test defining $\mathcal D_\kappa$ through $\lfloor\lambda\log_2 a\rfloor$ bits, and replace $2^{E_j(a)}>a$ by $2^{E_j(a)}>a^\lambda$. Call the smaller sum $F_\lambda(H)$. Then
$$
 \boxed{\quad
 B(Y,n)\ll F_\lambda(H)+H^{-0.0691},\qquad
 \ln|\mathcal J|-\mathcal H(\pi)\ll
 1+\ln Y\left(F_\lambda(H)+H^{-0.0691}\right).
 \quad}\tag{10}
$$

The issue is to remove the intervening clocks while retaining a density exponent below $1/2$. The crude offset bound from §3 no longer suffices. For a record with length $j>0$, total clock $t=E_j(a)$ and multiplier $m=3^j/2^t$, read the offset from the **forward** end. It satisfies
$$
 \frac{V_j}{m}=\frac13\sum_{i=0}^{j-1}\frac{2^{E_i(a)}}{3^i}
 \le C_\kappa 2^{(\kappa-\gamma)j}.
$$
This follows by telescoping $2^{E_i(a)}S^i a/3^i$, using every record inequality. Thus at fixed $j,t,y$ the possible origins lie in an interval of length $O_\kappa(2^{(\kappa-\gamma)j})$ about $y/m$, and distinct words have distinct origins.

On the extended short part $t\le\lambda\log_2 a$, the multiplier satisfies $m\le(3/2)^j\le a^{\lambda(\gamma-1)}$ and $m a\le y$. Therefore the total weight at fixed $j,t,y$ is
$$
 \begin{split}
 O_\kappa(m\,2^{(\kappa-\gamma)j})
 &\ll_\kappa
 \min\big(a^{\lambda(\kappa-1)},
          y a^{\lambda(\kappa-\gamma)-1}\big)\\
 &\le y^\xi,\qquad
 \xi=\frac{\lambda(\kappa-1)}{1+\lambda(\gamma-1)}<0.494 .
 \end{split}
$$
In the first inequality use any one admissible $a$ at those indices. There are $O_\kappa((1+\ln y)^2)$ pairs $j,t$ since $y\ge a 2^{-(\kappa-\gamma)j}\ge a^{1-\lambda(\kappa-\gamma)}$. The cone estimate therefore makes the entire extended short part $o(\sqrt Y)$ uniformly at the targets. In particular every remaining heavy entry in (10) can be charged to records longer than the extended cutoff.

For the entropy bound, the part with $\log_2 a<t\le\lambda\log_2 a$ has negligible first moment even before the return prices are applied. Indeed $y+1\le(a+1)(3/2)^j$ implies $a\gg Y^{1/(1+\lambda(\gamma-1))}$. The possible origins satisfy the original $\mathcal D_\kappa$ condition. Each contributes at most $O_\kappa(1+\ln a)$ times, since $j\le t$. Thus summing (8) with this extra logarithm gives mean $O(Y^{-c_2})$ for some $c_2>0$. With the just-proved supremum bound its entropy cost is bounded. This handles all terms newly added to the short part.

Finally, on $2^h\le a<2^{h+1}$ every remaining origin has shortcut odd counts $s_i$ with
$$
 \gamma s_i-i\ge -(1-\gamma/\kappa)\lambda h
 \qquad(0\le i\le\lfloor\lambda h\rfloor).
$$
The cited theorem bounds their number by
$O(2^{(0.93084+0.989(1-\gamma/\kappa)\lambda)h})$.
The exponent is less than $1-0.0691$. Sum reciprocals and use the same return argument as for (9), proving (10). The same method permits any fixed tail exponent below $0.06916$ by taking $\kappa$ sufficiently close to $\gamma$ from above.

### 4.2. The threshold $2^t\le a^{1/(\gamma-1)}$

One can extend the clock cut still further while retaining $\sqrt Y$ as the definition of heavy. Write $\lambda_c=1/(\gamma-1)=1.7095\ldots$. For $1\le\lambda\le\lambda_c$, the full density from records with $2^t\le a^\lambda$ is
$$
 \ll_{\kappa} y^{\theta_\lambda},\qquad
 \theta_\lambda=\frac{\lambda(\gamma-1)}{1+\lambda(\gamma-1)} .
 \tag{11}
$$
There is no logarithmic factor. At $\lambda=1$ the power is attained up to constant factors by the records from $a=2^{j+1}-1$ through $j$ gaps equal to one. Indeed $y=2\cdot3^j-1$ and their density contribution at depth $j$ is $(3/2)^j$. At every fixed $\lambda>1$ in the stated interval, the bound in (11) improves to little-oh using the Subspace Theorem as explained below. At $\lambda_c$ this gives $o(\sqrt y)$, so (10) even permits $F_{\lambda_c}(H)$ in place of $F_{5/3}(H)$. A retained origin must have a forward prefix of duration $t$ with $(3/2)^t>a$.

For the proof put $q=t-j$, the number of even shortcut departures. In addition to the record bound on $E_i$, we have $E_i\le i+q$. Thus
$$
 \frac{V_j}{m}\le\frac13\sum_{i<j}
     \min(2^{(\kappa-\gamma)i},2^{q-(\gamma-1)i})
 \ll_\kappa 2^{\omega q},\qquad
 \omega=\frac{\kappa-\gamma}{\kappa-1}.
$$
The two geometric sequences cross at $i=q/(\kappa-1)$. The weight at each fixed $q,t,y$ is therefore at most $C_\kappa 2^{(\gamma-1)t-\gamma q+\omega q}$ by counting integer origins as above. Since $y\ge m a$,
$$
 t\le\frac{\log_2 y+\gamma q}{\gamma-1+1/\lambda}.
$$
Sum the geometric bound over $t$ up to this value. For each $q$ the result is
$$
 \ll_\kappa y^{\theta_\lambda}\,
              2^{-q\,[\,\gamma(1-\theta_\lambda)-\omega\,]}.
$$
Here $\theta_\lambda\le1/2$ and $\omega\le2-\gamma<\gamma/2$. This proves (11) and bounds the tail in $q$ uniformly.

For fixed $q$, the [fixed number of even departures bound (5)](../atg/late-trace.md#4-a-short-proof-for-the-polynomial-endpoint) derived there from [Evertse's Subspace Theorem](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf#page=5) gives $t\le(1+\epsilon)\log_2(a+1)+O_{q,\epsilon}(1)$. For a fixed $\lambda>1$ choose $1+\epsilon<\lambda$. The same geometric sum for this fixed $q$ now costs $O_{q,\epsilon}(y^{\theta_{1+\epsilon}})$. Truncate the uniform tail in $q$, then send $y$ to infinity, proving little-oh. The entropy check for the enlarged short part is unchanged, since the first moment argument of §4.1 still provides a power saving. These additional exclusions do not change the uniform tail exponent in (10).

## 5. Exact tests and the remaining obstruction

[Code](record_upper.py) · [Data](record_upper.json) · [First handoff](handoffs/record-upper.json) · [Extended cutoff](handoffs/record-extension.json)

Run `python -B inverse/record_upper.py --check`. For $\kappa=8/5$ the code computes the cone law by keeping the slack $5P_i-8i$. With $d$ gaps left, slack at least $3d$ guarantees that every continuation passes. From an unrestricted trit row subtract only the corrections for the finitely many first gaps that can still cause a failure. A separate enumeration of all forward record prefixes then reconstructs the full law on all odd targets below 256 through depth seven.

At depth three, $y=17$ is heavy for $Y=12$ and has density between $3.55258$ and $3.55259$, all from short records. Thus removing short records without an onset check already fails. At depth seven $y=121$ is heavy for $Y=82$, with short part in $[3.37415,3.37416]$ and long part in $[5.96651,5.96652]$.

| $Y=n$ | $H$ | Eligible low origins | Terms of $F(H)$ | Enclosure |
|---:|---:|---:|---:|---:|
| 64 | 32 | 8 | 3 | $[.06872,.06873]$ |
| 256 | 64 | 12 | 20 | $[.10828,.10829]$ |
| 1,024 | 256 | 33 | 26 | $[.17819,.17820]$ |
| 4,096 | 1,024 | 90 | 30 | $[.01469,.01470]$ |
| 16,384 | 1,024 | 90 | 11 | $[.00256,.00257]$ |

For (10), the replay checks $2^{158496}<3^{100000}<2^{158500}$ and the two resulting rational inequalities $\xi\le14625/29624<.494$ and $0.06916-0.989(1-\gamma/\kappa)\lambda\ge164329/2377500>.0691$. At $Y=n=4,096$ and $H=1,024$ the extended prefix requires 50 origins, 17 visits and $F_{5/3}(H)\in[.01341,.01342]$. With the critical cut of §4.2 the corresponding values are 48, 15 and $F_{\lambda_c}(H)\in[.01208,.01209]$. The latter uses the integer comparison $3^t>2^t a$.

The constants in the power estimates are unspecified. These enclosures are for the displayed finite low-origin sums only. The checks use the [same positive-inversion and return controls](shell-return.md#7-tests-and-context). A change of odd addend to $+5$ permits a negative predecessor at a legal trit branch, $-1$ destroys the contraction of the forward weights, and a planted exit changes the cap test without changing the trit sums.

**What the strict prefix requirement can miss.** On any escaping trajectory from $a$,
$$
 E_j(a)=\gamma j+\log_2(a/S^j a)-\log_2 W_j(a)\le\gamma j+O_a(1)
$$
by reciprocal packing. Consequently $E_j(a)-\kappa j$ attains a last maximum at some index $l$. The positive odd start $S^l a$ then satisfies the strict prefix requirement for **all** subsequent times. Thus an argument based only on the rarity of record words cannot remove the last fixed origins. It must address their integer realizability through arbitrarily high future intervals. This is where the constructive upper still stops.

The cited cone argument and the [earlier shell tests](shell-return.md) supply the direct literature context. Mali's local abstract search used “Syracuse ternary density harmonic mass last visits to an interval occupancy escape flux Collatz first return shell”. The estimates here concern the positive-integer part of the law on one interval. They give no bound on the maximum reached from a specific remaining origin.
