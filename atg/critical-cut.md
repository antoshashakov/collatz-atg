# A short interval and an explicit profile for the negative lifts

**Paper bounds on actual first exits.** Let $\gamma=\log_2 3$, $\nu=1-\gamma/2$ and $c=\nu\ln2$. We reduce the [widened negative-lift test](../rigidity/lift-annulus.md) to an interval of log length $\nu D$. For the trial using zero below the cutoff the surviving charge is an explicit increasing linear function of log size times a trit density, up to $O(D^{-1})$ in absolute harmonic mass. A second trial reverses the direction of this linear function. Neither makes the whole charge small.

## 1. A flexible finite upper

Use $X=2^k$, $k=12D$, $N=X/32$, $L\ge3X$. Write $T$ for the shortcut map, $W_L$ for [the first-exit weight](finite-flux.md#1-statement) and $\Lambda_{k,L}$ for [the normalized squared late error](../research/late.md). The shortcut density transfer is
$$
 Bf(y)=\tfrac12 f(2y)+\tfrac32\mathbf1_{y\equiv2\bmod3}f((2y-1)/3).
$$
Put $\ell=\lfloor D/32\rfloor$, $\rho_*=\rho_\ell$ with $\rho_i$ the [stationary trit approximants](trit-flux.md#1-the-upper-bound), $M=D(D+1)/2$. For $1\le H\le D$ set
$$
        q=2^D,\qquad A=Hq,\qquad Z=A2^{\nu D}.
$$
Real cutoffs are permitted. The exact two choices of upper cutoff at date $j$ are
$$
 Z_j=Z \quad\text{or}\quad Z_j=A2^{\nu j}
                \qquad(1\le j\le D).                             \tag{1}
$$
They may also be chosen arbitrarily in $[A2^{\nu j},Z]$. Put
$$
 u(x)=\sum_{m\ge1}\frac qm\,\mathbf1_{1\le mq-x\le m}.
$$
Choose $0\le u_j(x)\le u(x)$, imposing $u_j(x)=0$ whenever $T^j x>Z_j$. Define
$$
 g_j(x)=\begin{cases}
 u_j(x)&x\le Z_j,\\
 \rho_*(x)&x>Z_j,
 \end{cases}
 \qquad
 h(y)=\frac1M\sum_{j=1}^D(B^j g_j-g_j)(y).
$$
In particular one can take $u_j=0$ for every $j$. For $D$ sufficiently large we obtain
$$
 \boxed{\quad
 \Lambda_{k,L}\le C\sum_{A\le y\le Z}h(y)W_L(y)/y
    +\begin{cases}
       O(H/D)& Z_j=Z\text{ throughout},\\
       O(H/D+D^{-1/2})&\text{in general}.
     \end{cases}\quad}                                            \tag{2}
$$
An even narrower restriction uses only $y$ with $A\le y\le Z_j$ in each summand. The removed large outputs have negligible **positive** charge, even before multiplication by $W_L$.

A separate freedom allows arbitrarily signed additions to $g_j$ on individual $x$ with **both** $x,T^j x$ in $[A,Z_j]$. This preserves the actual signed sum exactly. In particular positive parts can be taken after any such internal transfers. The reason is $W_L(x)/x=(3^{p_j(x)}/2^j)W_L(T^j x)/T^j x$ for $p_j(x)$ odd departures. Here every intermediate value stays below $L$ by the elementary maximum growth bound. This freedom can redistribute the mass, but does not by itself lower the signed cost.

The needed upper is still a nonpositive liminf of the signed expression for one choice with $H=o(D)$. That would imply $\Lambda_{k,L}\to0$ on a subsequence. The [integral rank-$N/16$ approximation](../research/late.md#2-an-actual-integral-approximation) adds a vanishing normalized norm error with zero denominator and divisible-error exponents. The [Lean criterion](../research/late.md) would give boundedness.

## 2. The two discarded regions

The comparison to the actual late fraction is the [compact replacement identity in the widened test](../rigidity/lift-annulus.md#3-comparing-to-the-actual-late-count). In that proof replace the stationary depth by $\ell$, which is still a fixed fraction of $D$. One has $B\rho=\rho$ and $\|\rho-\rho_*\|_1\ll_B D^{-B}$ for every fixed exponent $B>0$ using Haar mean norms. Here the first equality follows by separating gap one in the odd transfer and the second by the [summable trit estimate](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here). In the cited comparison, the input with $\rho_*$ at every date has signed cost $c\mu+O(D^{-1})$ against a cutoff equal to one through $X^{1/4}$ and tapering to zero by $X^{1/2}$, where $\Lambda_{k,L}\le C_0\mu+O(D^{-1})$. Each change to $g_j$ on $x\le Z_j$ cancels exactly in that signed cost since every image through $D$ lies below $X^{1/4}$. This proves the starting upper before discarding outputs.

**Lower region from $u_j$.** For $y<A$ use [the widened-lift calculation (2)](../rigidity/lift-annulus.md#2-both-discarded-regions). If $x=mq-b$ with $1\le b\le m$, the first $D$ bits agree with $-b$. Put $b_i=-T^i(-b)$ and $V_j=\prod_{i<j,\ b_i\text{ odd}}3b_i/(3b_i-1)$. Then $T^j x\ge x b_jV_j/b$ and $\sum_{j\ge0}(b_j V_j)^{-1}\le6$. Hence $T^j x<A$ occurs on at most $12H$ dates. The incoming contribution at such a date is at most $2/m^2$ for each $b$, and $m\le 2Hq$. The total after division by $M$ is $O(H/D)$.

**Lower region from $x>Z_j$.** Split these inputs into intervals $(2^t Z_j,2^{t+1} Z_j]$ with integers $t\ge0$. Set $v_j=\log_2(Z_j/A)$. Since $T^j x\ge x3^{p_j(x)}2^{-j}$, a visit below $A$ requires
$$
     p_j(x)<j/2-\frac{v_j-\nu j+t}{\gamma}.
$$
In each such interval the input weight $\rho_*(x)/x$ on this event is at most
$$
               C\exp\big(-c_1(v_j-\nu j+t)^2/D\big).             \tag{3}
$$
Indeed only $j$ with $v_j\le j$ need be considered. On a period $2^j3^\ell$ the parity word is exactly fair independently of $\rho_*$ by the Chinese remainder theorem. In the common-cutoff case $2^D3^\ell<Z$. For the varying cutoff, $2^j3^\ell\le A2^{\nu j}$ for all $j\le D$ since $(1-\nu)D+\gamma\ell<D$. Thus full periods and one extra period suffice, followed by the binomial tail bound. Each incoming coefficient divided by the endpoint is at most the input coefficient divided by $x$. When $v_j=\nu D$, summing (3) over $j,t$ costs $O(D)$ by the two Gaussian sums. In general it costs $O(D^{3/2})$. Divide by $M$.

**Upper region.** On $y>Z_j$ the part from $u_j$ is zero. In $B^j$ separate the words with $p\le0.55D$ odd departures, writing this restricted transfer as $B^j_0$. On a trit period,
$$
             \|B^j_0\rho_*-\rho_*\|_1\ll_E D^{-E}                \tag{4}
$$
for every $E>0$. Indeed the full difference is at most $2\|\rho_*-\rho\|_1$ and the removed mean is the corresponding binomial probability. Each word maps a uniform trit variable under its affine map with mass $2^{-j}$. For input period $3^\ell$ the output of a word with $p$ ones has period $3^{p+\ell}$. Therefore (4) has period at most $3^{\ell+\lfloor0.55D\rfloor}<A$, permitting the same upper for the harmonic cost per octave. Truncating the nonnegative inputs below $Z_j$ can only reduce the positive part here.

For the remaining words with $p>0.55D$ count their inputs $x>Z_j$ directly. Each octave costs an exponentially small harmonic weight by the same period argument as (3). Only $O(D)$ octaves contribute since $T^j x\le X^{1/2}$ requires $x\le2^D X^{1/2}$. This proves the claimed positive bound for the upper region and completes (2).

## 3. What the surviving charge looks like

Write $h^0$ for $h$ with all $u_j=0$ and $t(y)=\log_2(y/A)$. The following approximations hold **before testing against any labels**. On $0\le t\le \nu D$ put
$$
      P_{\rm fixed}(t)=\frac{t}{\nu M},\qquad
      P_{\rm moving}(t)=\frac{\nu D-t}{\nu M}.
$$
Extend each by zero outside this interval. For the respective two choices in (1),
$$
 \boxed{\quad
   \sum_{1\le y\le X^{1/2}}
      \frac{|h^0(y)-\rho_*(y)P(t(y))|}{y}
       \ll
       \begin{cases}
         D^{-1}&\text{fixed},\\
         D^{-1/2}&\text{moving}.
       \end{cases}\quad}                                         \tag{5}
$$
The harmonic sum of either model profile is $c+O(D^{-1})$. Indeed the arithmetic period $3^\ell$ is exponentially smaller than $A$ and the mean is one. Partial summation replaces the sum by $\ln2\int_0^{\nu D}P(t)\,dt=cD/(D+1)$ with exponentially small error. In particular the positive test with $W_L$ replaced by one has constant cost.

For the actual $W_L$, the signed cost on $[A,Z]$ changes by $O(H/D)$ when the admissible $u_j$ are put back. The compact identity applies separately at each date. Nothing changes above $Z$, and the absolute cost of the additional lower terms is $O(H/D)$ by §2 and the bound $\sum_{x<A}u(x)/x\ll 1+\log H$. This last bound follows by summing $2/m^2$ over $b\le m$ and $m\le 2H$. Thus (5) identifies the remaining signed cost for the whole family, up to these errors. It does not claim absolute approximation of $h$ for arbitrary $u_j$.

### 3.1. Keeping the conditional trit distribution

Use Haar probability on $\mathbb Z_3$, let $P_m$ project to $m$ trits and put $\Delta_m=P_m-P_{m-1}$ for $m\ge1$. Let $R_{j,p}$ be the density obtained by starting with $\rho_*$, following $j$ independent fair shortcut rules and retaining the words with $p$ ones. On $\mathbb Z_3$ the two rules are the affine maps $z/2$ and $(3z+1)/2$ acting regardless of parity. This is a subprobability density, of mass $\Pr(\operatorname{Bin}(j,1/2)=p)$. We need the following uniform estimates, in trit mean norm, for each $E>0$,
$$
 \begin{aligned}
  &\sup_j\sum_p\|\Delta_m R_{j,p}\|_1\ll_E m^{-E},\\
  &\sum_{j\ge1}\sum_{p<m}\|\Delta_m R_{j,p}\|_1\ll_E m^{-E}.         \tag{6}
 \end{aligned}
$$

Take $a=\lfloor(1-\eta)m\rfloor$ with a sufficiently small positive $\eta$ depending on $E$. Bounded $m$ can be absorbed. For $p<a$ one can first replace $\rho_*$ by its projection to $\lfloor\eta m/2\rfloor$ trits, with error $O_E(m^{-E})$ by consistency of the stationary projections and their rapid mean convergence. The new outputs then have period strictly below $3^m$, so their differences vanish. For $p\ge a$ read back from the last rule to the $a$th one. The suffix has offset $V_a$ and clock $s_a$ in [the gap notation](odd-factor.md#2-extra-trits-while-observing-another-modulus). The initial part consists of $j-s_a$ fresh bits. Its trit image enters via multiplication by $3^a2^{-s_a}$. Replace the trits of $V_a$ above depth $a$ through $m$ with uniforms retaining $s_a$, by [the entropy comparison](odd-factor.md#2-extra-trits-while-observing-another-modulus) with finite modulus one. Restricting to $s_a\le j$ and recording the total $p$ costs no additional variation, since the fresh bits have the same law for the same clock. The translated high digits are still uniform. This proves the first estimate. The second follows by summing the first with one extra power through $4m$, then using the exponential binomial bound for $j>4m$.

Write $r_{j,p}=P_\ell R_{j,p}$ and $S_{j,p}=j-\gamma p$. For $y\ge A$ define
$$
 H_0(y)=\sum_{j=1}^D\left(
       \sum_p r_{j,p}(y)\mathbf1_{t(y)+S_{j,p}>v_j}
                  -\rho_*(y)\mathbf1_{t(y)>v_j}\right).
$$
Then
$$
       \sum_{A\le y\le X^{1/2}}\frac{|M h^0(y)-H_0(y)|}{y}
                           \ll_E D^{-E}.                         \tag{7}
$$
Indeed a word of count $p$ has endpoint $y=2^{-S_{j,p}}x+V$ with $0\le V\le (3/2)^D$. Its contribution to $B^j\rho_*$ at positive $y$ is exactly its trit density, since the admissible inverse branches are positive integers. The restriction $x>Z_j$ therefore imposes the threshold in $H_0$ with a shift by $V$ in ordinary endpoint units. For $p\le0.55D$ the harmonic cost of this shift for one word is bounded by
$$
       2^{-j}\frac{(3/2)^D+2\cdot 3^{\ell+\lfloor0.55D\rfloor}}{A},
$$
using its mean and period. This is exponentially small after summing all words and dates. The same period bound permits projection to depth $\ell$ by (6), paying the trit mean error on each octave. For $p>0.55D$ the genuine contributions are exponentially small in total by the input bound in §2. The projected comparison terms also cost exponentially little by their binomial masses and short period. This proves (7).

For the moving cutoff $v_j=\nu j$, replace every incoming threshold in $H_0$ by one. Its omitted part has $0\le t(y)\le\gamma(p-j/2)$, so the absolute harmonic cost per date is $O(1+\mathbb E|\operatorname{Bin}(j,1/2)-j/2|)=O(\sqrt j)$. The incoming sum without thresholds differs negligibly from $D\rho_*$ by (4) and the tail. Subtracting the outgoing terms leaves $\rho_*(D-t/\nu)_+$ up to $O(\rho_*)$ on $y\ge A$. Summing the errors, dividing by $M$ and using §2 below $A$ proves the moving case of (5).

### 3.2. The sharper error at a common cutoff

Let $S_j=j-\gamma p_j$ for independent fair bits in the count $p_j$ and put
$$
  F_D(v)=\sum_{j=1}^D\Pr(S_j>v),\qquad
  F_b^0(v)=\sum_{j=0}^b\Pr(S_j>v)
$$
with the second sum zero for $b<0$. Uniformly for real $v$ and nonnegative $s$,
$$
      |F_{D-s}^0(v-s+\gamma m)-F_D(v)|\ll 1+s+m                 \tag{8}
$$
for integer $s,m\ge0$. Removing dates costs at most $s+1$. The expected number of visits of $S_j$ to any interval of length $w$ is $O(1+w)$, by stopping at first entry, allowing $O(w+1)$ further dates and applying the exponential lower-tail bound subsequently, since $\mathbb ES_j=\nu j$. This proves (8).

For $m\le\ell$ let $\mu_{m,s}$ be the density at depth $m$ of $V_m\bmod3^m$ with $s_m=s$, including the clock probability, and $d_{m,s}=\Delta_m\mu_{m,s}$. We have
$$
 \sum_s d_{m,s}=\Delta_m\rho_*,\qquad
 \sum_s(1+s+m)\|d_{m,s}\|_1\ll_E m^{-E}.                          \tag{9}
$$
The first is consistency of the stationary law. For the second, resample the last trit of $V_{m-1}$ preserving its clock and append the last gap, which just translates this trit. More precisely the resampled digit is digit $m$ of the offset with $m-1$ gaps. This uses the same entropy comparison as (6). Up to $s=4m$ take one additional power in the error. Beyond $4m$ the geometric-clock tail handles the weight.

In the common-cutoff case set $v=\nu D-t(y)$. For the incoming part in $H_0$, the degree-zero component of each $r_{j,p}$ gives $F_D(v)$. For each $1\le m\le\ell$ take the component $\Delta_m R_{j,p}$, prior to multiplying by the real threshold. The part $p<m$ costs $O_E(Dm^{-E})$ in harmonic mass by (6) and the short period. For $p\ge m$, cut off the suffix through the $m$th one. It determines the first $m$ trits, and with $s$ bits used the remaining count is independent binomial on $j-s$ bits. Thus this part, summed over $j,p$, is exactly
$$
            \sum_{s\ge m} d_{m,s}(y)\,
                    F_{D-s}^0(v-s+\gamma m).
$$
By (8) and (9) its replacement by $(\Delta_m\rho_*)(y)F_D(v)$ costs $O_E(Dm^{-E})$ in absolute harmonic mass. This estimate holds even though $v$ varies with $y$, since the pointwise error is bounded by a short-period nonnegative function of the indicated mean times an absolute constant. Summing over $m$ gives a total cost $O(D)$. This is where keeping the exact suffix clock in (9) helps.

Finally, for $0\le v\le\nu D$,
$$
  F_D(v)=D-v/\nu+
    O\big(1+\sqrt D\,\exp(-c_2(\nu D-v)^2/D)\big).                \tag{10}
$$
Indeed $\sum_{j\ge0}\Pr(S_j\le v)=v/\nu+O(1)$. The expected first strict crossing time equals $v/\nu+O(1)$ by the bounded overshoot and drift identity, with finite expectation by the binomial tail. Later returns cost $O(1)$ by the same tail from the crossing level. Dates after $D$ in this infinite sum cost the Gaussian error in (10), by summing the binomial estimate through $2D$ and then an exponential tail. For $v<0$, $F_D(v)=D+O(1)$ directly. Thus the incoming approximation $\rho_* F_D(v)$ minus $D\rho_*\mathbf1_{v<0}$ agrees with $M\rho_* P_{\rm fixed}(t)$ up to $O(D)$ in absolute harmonic mass. The Gaussian term has height $O(\sqrt D)$ on a width of order $\sqrt D$ in $t$, and $\rho_*$ has bounded harmonic mass on each octave. Together with (7) and §2 this proves the fixed case of (5).

## 4. Consequences and checks

For the same cap the two full profile sums against $W_L/y$ differ by $O(D^{-1/2})$. Indeed the two compact replacements had exactly the same signed total under the logarithmic cutoff. Equation (5) prices both replacements, and both model profiles are supported where the cutoff is one. More generally a bounded signed mixture of the two with coefficients adding to one still has model total $c+O(D^{-1})$ against the test one. So simply changing the slope of this linear profile does not give a vanishing upper.

[Exact script](critical_cut.py) · [Data](critical-cut.json) · [Handoff](handoffs/critical-cut.json)

The script uses integer square roots to find the cuts $A2^{\nu j}$. It computes the coefficients below $Z$ by forward enumeration. For $D=6$ all 303 output sites are also checked by direct inversion for both cuts. For comparison with the model it uses integer counts of dates, differing on the interval from $MP(t)$ by at most one. The cap for the compact checks is chosen just large enough that the first $D$ iterates from $x\le Z$ stay internal. At $D=6$ the transferred positive and negative weights balance exactly, each exceeding 0.23 for the fixed cutoff. The $D=7$ check uses depth one to test nonconstant trit weights. These tests concern the finite arithmetic, outside the asymptotic range of (2) and (5).

Mali's local search for *Collatz tilted clock trit renewal stationary terminal* returned [the negative-cycle splice](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-e4f051825a) and [a tilted ballot kernel](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-128f7126b3). They concern arithmetic at a minimal counterexample and a zero-drift walk respectively. Here the log-size walk has strictly positive mean and we retain trit and clock information in (6)–(9). The particular inverse operator, internal weights and positivity of both legal inverse branches are essential to the finite identity. See [changed-map controls](odd-factor.md#6-a-shorter-remaining-sum-for-the-negative-progression).
