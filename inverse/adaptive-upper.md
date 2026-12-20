# An adaptive upper bound with the same arithmetic test for both labels

**Paper result.** The [constant-multiplier construction](hankel-upper.md) can charge an arbitrarily long transient exponentially. Here the multiplier varies with a trit residue. It still gives a strictly contracting full-ring mean and simultaneous divisibility at two and three. On every path before a repetition, the total real distortion now stays bounded independently of its length, up to an exponentially small source tail. A periodic failure makes the weighted norm grow exponentially. A divergent path has a different signature.

This is a construction of an upper estimate. The estimate needed on the **positive representatives** remains open. In particular there is no proof of Collatz here.

## 1. Adaptive arithmetic multiplier

Set $s=3/2$, $A=2\sqrt2$, $B=3\sqrt3$. For an integer $M\ge1$ write $r_M(x)\in[1,3^M]$ for the least positive trit representative and put

$$
 d(r)=89+6\max\{0,\lfloor(3r-89)/6\rfloor\},
 \qquad c_M(x)=1+\frac{2}{d(r_M(x))}.
$$

The numerator and denominator are units at two and three since $89\equiv5\bmod6$. The coefficients lie between $1$ and $91/89$. With $w(x)=3x/(3x+1)$,

$$
 w(x)^s c_M(x)>1\quad(x>21\text{ odd}),\qquad
 w(1)^s c_M(1)<1 .
 \tag{1}
$$

Indeed, if $d=89$ then $(91/89)^2>(70/69)^3$, covering $x\ge23$. Otherwise $d\le3r_M(x)\le3x$ and $1+2u>(1+u)^{3/2}$ for $0<u\le1/69$, by squaring. Finally $c_M(x)-1\ll1/x$ when $x\le3^M$.

The periodic transfer starts at $V_{0,M}=1$ and obeys

$$
 A V_{j+1,M}(y)-V_{j+1,M}(2y)=
 B\,{\bf1}_{y\equiv2\bmod3}\,
 c_M((2y-1)/3)V_{j,M}((2y-1)/3).
 \tag{2}
$$

The depth-$j$ function has period dividing $3^{M+j}$. In the depth-$n$ test **keep $M=n+1$ fixed through the whole recurrence**, and write $V_n=V_{n,n+1}$. The system has a unique solution along each doubling orbit. Backwards here means inverse Collatz, so conditioning on its first positive gap yields

$$
 V_{j+1,M}(y)=\sum_{\substack{e\ge1\\3\mid 2^e y-1}}
  B A^{-e} c_M((2^e y-1)/3) V_{j,M}((2^e y-1)/3).
$$

For positive odd columns this is simultaneously a trit condition, a binary gap weight and a positive real path calculation,

$$
 \frac{V_n(y)}{y^s}
 =\sum_{S^nx=y}x^{-s} R_n(x),\qquad
 R_n(x)=\prod_{i=0}^{n-1} w(S^i x)^s c_{n+1}(S^i x).
 \tag{3}
$$

In fact each step has $B A^{-e}/y^s=w(x)^s/x^s$ for $x=(2^e y-1)/3$. The congruence in [the original transfer](hankel-upper.md#1-objects-caps-and-transfer) remains exactly the same.

## 2. What the construction guarantees at three places

* **Real full-ring mean.** Averaging (2) on the ring at depth $j+1$, the active parents cover each child once. Positivity gives

$$
 3^{-(M+n)}\sum_{y\bmod3^{M+n}}V_{n,M}(y)
 \le \left(\frac{91\sqrt3}{89(2\sqrt2-1)}\right)^n .
 \tag{4}
$$

The ratio is below one, directly by squaring. The extra trit address increases the ring length. It introduces no loss in this mean.
* **At three.** At every extension of $v_3$ with $v_3(3)=1$, the cyclic denominator $8^{3^{m-1}}-1$ for units mod $3^m$ is a unit. Thus $v_3(V_n(y))\ge 3n/2$ by (2), for every residue. The value vanishes on multiples of three when $n>0$.
* **At two.** At each extension of $v_2$ with $v_2(2)=1$, the denominator above is odd. Expand (2) at $y/2$ in powers of $A$ as in [the dyadic argument](dual-divisibility.md#3-a-dyadic-expansion-and-an-elementary-bound). Its terms with total exponent $J_n<q$ contain the same congruence $y\equiv\sum_{i=1}^n 3^{i-1}2^{J_i}\bmod3^n$. Each extra factor $c_M$ is evaluated at a trit child and is a dyadic unit. The positive-column obstruction to this congruence is unchanged. Consequently on $1\le y\le2^n$ one has $v_2(V_n(y))\ge(3/2)\lfloor K\sqrt n\rfloor$ for all sufficiently large $n$, with $K=1/2$ elementarily, or any fixed $K$ using [Evertse with fixed blocks](dual-divisibility.md#4-fixed-blocks-remove-every-fixed-square-root-constant). Division by $y^s$ on the odd columns preserves these two local lower bounds, in a further extension if needed.

All coefficients of $V_{j,M}$ lie in the fixed field $\mathbb Q(\sqrt2,\sqrt3)$, since (2) uses only that field. Projecting the quotient $V_{j,M}/B^j$ to its even and odd total-gap parts is a quadratic field trace as in [the constant version](hankel-upper.md#4-what-the-arithmetic-actually-gives). Integrality at two and three imposes no size bound at the other places.

## 3. Explicit finite Hankel upper bounds

Take the [two finite bits, box and dyadic windows](hankel-upper.md#1-objects-caps-and-transfer) with $Y=2X+N$, $N=X/32$, $L\ge3X$, and define

$$
 P_n(L,\theta)=
 \sum_{\substack{21<y\le L\\y\ \rm odd}}
 y^{-s}(V_n(y)-\theta)_+,\qquad 0\le\theta<1.
$$

For every depth $n$ take $Z$ all ones, $G=0$, $b=0$ and any $q\ge4\log_2 N+4$. The rank is one, at most $N/16$ for $X\ge512$. Write $E=H_X-Z$. Then

$$
 \boxed{
 \begin{aligned}
 \|E(c_L)\|_F^2&\le\frac{NY^s}{1-\theta}P_n(L,\theta),\\
 \|E(b_L)\|_F^2&\le\frac{NY^s}{1-\theta}
       \big(P_n(L,\theta)+R_n^{\rm exit}(L)\big).
 \end{aligned}}
 \tag{5}
$$

Here $R_n^{\rm exit}(L)=\sum_{x>0,\ x\ {\rm odd},\ x+1>(2/3)^n(L+1)}x^{-s}$, which is $O((3/4)^{n/2})$ at $L=2^n$.

**Proof.** For a bad start of the cycle bit, every odd step stays above 21, so (1) gives $R_n(x)\ge1$ and the terminal has the same bad bit. The same holds for an exit later than the first $n$ odd steps. An earlier exit costs at most $R_n^{\rm exit}(L)$ by real growth, including the intervening even values. For either bit, sum (3) against $1-f(y)$ over the terminal box. Subtracting $\theta$ times the bad reciprocal mass and then dropping its indicator costs at most $P_n$. Finally use [the exact Hankel multiplicity bound](hankel-upper.md#2-a-common-estimate-for-real-errors). $\square$

These are constructive upper bounds from a recursion independent of either bit. For either target, the corresponding right side at most $N^{2/3}/4$ gives the [required mixed-error estimate](../rigidity/hankel-precision.md#2-explicit-thresholds-for-the-two-finite-labels). The arithmetic challenge is to achieve this for arbitrarily large dyadic $X$.

## 4. Real distortion and the two independent open tests

If $x\le2^n$, then $S^i x\le (3/2)^n(x+1)-1<3^{n+1}$ for $0\le i\le n$. Thus all trit representatives in (3) are actual positive integers, and $c_{n+1}(S^i x)-1\ll 1/S^i x$. Along any distinct segment the product is bounded uniformly by [reciprocal compression](trace-rank.md#2-reciprocal-summability-for-an-individual-path). A trajectory reaching 1 then loses weight by the fixed factor in (1) at every further odd step. The remaining source tail satisfies

$$
 \sum_{\substack{x>2^n\\x\ \rm odd}}x^{-s}R_n(x)
 \ll \left(\frac{91}{89\sqrt2}\right)^n .
 \tag{6}
$$

This follows from $w\le1$ and the uniform bound on $c_M$.

**Cycle test.** The following are equivalent for fixed $0\le\theta<1$.

1. There is no nontrivial cycle.
2. For each fixed $L>21$, $P_n(L,\theta)\to0$.
3. The global sequence $P_n(\infty,\theta)$ is bounded.

Under 1, all trajectories either escape or reach 1. For each fixed source the contribution to a fixed terminal $y>21$ eventually vanishes. The truncated source weights are uniformly dominated by $C x^{-s}$ and (6) handles the rest, giving 2 and 3. Conversely, a nontrivial odd cycle has all states above 21. On this fixed cycle (1) has a uniform strict margin for large $n$. Taking one fixed source on the cycle makes the mass inside any fixed $L$ containing the cycle grow exponentially for all late $n$. Subtracting $\theta$ cannot remove it. This refutes 2 and 3.

A proof of 2 would supply (5) for $c_{3X}$ by fixing each $L=3X$ first, then choosing a depth as late as needed. The mixed-error criterion excludes the unit witnesses of an extra cycle, giving **noNontrivialCycle**. Alternatively, to prove 3 it suffices to find any subexponential upper bound on a subsequence, since the counterexample gives exponential growth at every late depth. The mean estimate (4) alone has the wrong normalization for this use.

**Joint test.** Both official steps hold if and only if $\liminf_n P_n(2^n,\theta)=0$. In the absence of extra cycles the limit equals

$$
 \sum_{\substack{x>0\ \rm odd\\x\ \rm escaping}} x^{-s}
 \prod_{i\ge0}\left[w(S^ix)^s
 \left(1+\frac{2}{d(S^i x)}\right)\right].
 \tag{7}
$$

Every factor on such a path is above 1 by (1). The product is finite by the distinct-path estimate. A fixed escaping source is inside the terminal cutoff eventually because $(3/2)^n(x+1)<2^n$ for large $n$. A convergent source contributes zero eventually to the range $y>21$. The same domination and tail bound prove (7) first at $\theta=0$. The subtracted part tends to zero by domination by $\theta y^{-s}$ and pointwise decay at each fixed $y>21$. Extra cycles instead give exponential growth inside the cutoff by the cycle argument.

For the implication through the requested matrix criterion, choose each dyadic $X$ first, then a good depth $n$ with $2^n\ge3X$. Both terms in (5) can be made small enough to meet the mixed-error threshold. The [local rank theorem](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps) would then forbid both the unit witnesses from a nontrivial cycle and those from an escaping path. This gives both official steps. To treat escape alone without any cycle hypothesis the uninflated estimate in [the first construction](hankel-upper.md#3-exact-open-estimates-and-logical-use) is available.

## 5. What remains

The improvement is a bounded distortion estimate on distinct paths while keeping the finite-place control. The estimates in §4 are **tests**, with the difficult direction still open. Existing evidence does not justify passing from the mean on $3^{2n+1}$ trit residues to the positive weighted range, or deleting poles outside two and three in a product-formula calculation. [Tests against signed, fractional and planted controls](pressure-tests.md) identify several failures of such an inference.
