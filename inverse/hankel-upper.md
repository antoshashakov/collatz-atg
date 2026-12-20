# Constructing an upper bound on the two finite Hankel matrices

**Status.** Paper estimates for the actual positive map. Both estimates are unconditional. Their right sides have an open arithmetic term. No mixed-error bound at the required scale has been proved for an unbounded sequence of windows.

The approximation is explicit. Take $Z$ to be the all-ones matrix, $G=0$, and $E=H_X-Z$. Thus $b=0$, any $q$ works, and the rank is one. The work is to bound the real residual by a trit transfer that can also be evaluated at two finite places. The trit transfer uses no oracle for the labels. It has a contracting mean and large dyadic and ternary valuations on precisely the positive columns used below. These properties do not yet control their real size.

## 1. Objects, caps and transfer

Use [the local Hankel paper](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). Take dyadic $X\ge512$, $N=X/32$, $Y=2X+N$ and $L\ge3X$. The rectangular array has entries $f(m+j)$ for $X\le m<2X$ and $0\le j<N$. Use the shortcut $T(2u)=u$, $T(2u+1)=3u+2$ and the positive odd map $Sx=(3x+1)/2^{v_2(3x+1)}$.

* For $f=c_L$ the zeros enter a nontrivial cycle with the path staying in the box $[1,L]$.
* For $f=b_L$ the zeros leave the box at some finite time. In a finite computation this is detected before any state repeats.

Write $h=1-f$ on this box. Every start through 21 reaches 1 while staying below 1536. A zero of either bit cannot hit any such start before the event defining it. Put $s=3/2$. For positive gaps $e_i$ and $a_j=e_1+\cdots+e_j$ define

$$
 U_{n,\beta}(y)=
 \sum_{e_1,\ldots,e_n\ge1}
 \left(\frac{\beta^n}{2^{a_n}}\right)^s
 {\bf1}_{\,y\equiv\sum_{j=1}^n3^{j-1}2^{-a_j}\pmod{3^n}},
 \qquad U_{0,\beta}=1 .
 \tag{1}
$$

Use $\beta_c=381/125$ and $\beta_b=3$. A positive odd column has the exact inverse path identity

$$
 \frac{U_{n,\beta}(y)}{y^s}
 =(\beta/3)^{sn}
 \sum_{S^n x=y} x^{-s}\!
 \prod_{j<n}\left(\frac{3S^jx}{3S^jx+1}\right)^s .
 \tag{2}
$$

Each active gap in (1) takes $y$ to the positive odd integer $(2^e y-1)/3$. The trit congruence is equivalent to all successive divisions being integral. Multiplying the real factors proves (2). The same path therefore accounts for the binary gap sum, the inverse congruence and the real size. An input that leaves the box during an even run is counted as an exit on its **first shortcut** above $L$.

For $0\le\theta<1$ define a scalar depending only on the displayed finite range and the periodic transfer,

$$
 P_{n,\beta}(L,\theta)=
 \sum_{\substack{21<y\le L\\y\ {\rm odd}}}
 \frac{(U_{n,\beta}(y)-\theta)_+}{y^s}.
 \tag{3}
$$

The same definition at $L=\infty$ converges by (2).

## 2. A common estimate for real errors

Write $S_h(L)=\sum_{21<x\le L,\ x\ {\rm odd}}h(x)x^{-s}$. For either label,

$$
 \|E\|_F^2\le NY^s S_h(L).
 \tag{4}
$$

Indeed the weight of $u=m+j$ is its multiplicity among the entries, at most $N$. For a fixed odd part $x$ at most two of its doubles $u,2u$ lie in the observed range. If both occur the two weights are $u-X+1$ and $2X+N-1-2u$, summing to at most $N$. Halving preserves the bit and $x<Y$. This proves (4).

### Cycle matrix

For $f=c_L$, a bad odd start $x$ stays in the box with all odd values above 21. Every step has $3+1/S^j x\le 3+1/21<\beta_c$. Consequently its summand at $y=S^n x$ in (2) is at least $x^{-s}$. Also $h(y)=1$. Summing over bad starts,

$$
 S_h(L)\le \sum_{21<y\le L,\ y\ {\rm odd}} h(y) U_{n,\beta_c}(y)y^{-s}
 \le \theta S_h(L)+P_{n,\beta_c}(L,\theta).
$$

For **every depth** $n$ we obtain

$$
 \boxed{\ \|H_X(c_L)-Z\|_F^2\le
      NY^s\frac{P_{n,\beta_c}(L,\theta)}{1-\theta}\ } .
 \tag{5}
$$

Allowing the larger multiplier $\beta_c$ pays for a repeated cycle, including the additive $+1$ at each step. At $\beta=3$ the product in (2) decays along every periodic trajectory, so that replacement would lose the required direction.

### Escape matrix

For $f=b_L$ use the uniform constant

$$
 C=\sup\prod_{j<k}\left(1+\frac1{3S^j x}\right)^s <\infty ,
$$

where the supremum ranges over initial segments of the shortcut trajectory with distinct states, retaining the odd terms. Finiteness follows from [the elementary reciprocal bound](trace-rank.md#2-reciprocal-summability-for-an-individual-path). Fix $0\le\theta<1/C$.

If the orbit exits in the first $n$ odd steps, $x+1>(2/3)^n(L+1)$, because the maximum including intermediate even values is bounded by $(3/2)^n(x+1)-1$. Define

$$
 R_n(L)=\sum_{\substack{x>0,\ x\ {\rm odd}\\x+1>(2/3)^n(L+1)}}x^{-s}.
$$

A later exit has had no repeated shortcut state through those steps. The contribution of the start at $y=S^nx$ in (2), with $\beta=3$, is at least $x^{-s}/C$. Its terminal is in the box and has $h(y)=1$. The previous argument gives

$$
 \boxed{\ \|H_X(b_L)-Z\|_F^2\le
       NY^s \frac{R_n(L)+C P_{n,3}(L,\theta)}{1-C\theta}\ } .
 \tag{6}
$$

At the **computable cap $L=2^n$**, the elementary tail is $O((3/4)^{n/2})$. The cap can be much greater than $X$. A fixed linear cap would encounter the exact obstruction in [the local paper](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps).

## 3. Exact open estimates and logical use

The [mixed-error criterion](../rigidity/hankel-precision.md#2-explicit-thresholds-for-the-two-finite-labels) needs the right side of (5) or (6) at most $N^{2/3}/4$. All other requirements hold for $Z,G$ above, for example with $q=4\log_2 N+4$. The following two estimates would be sufficient, separately, at arbitrarily slow rates. A fixed $\theta$ is understood in the allowed range.

$$
 \liminf_{n\to\infty}P_{n,\beta_c}(2^n,\theta)=0
 \quad\text{or}\quad
 \liminf_{n\to\infty}P_{n,3}(2^n,\theta)=0.
 \tag{7}
$$

For either estimate, prescribe dyadic windows $X\to\infty$. For each one, take a sufficiently late good depth $n$ with $2^n\ge3X$ so the corresponding estimate meets the stated threshold. A bad cycle has a unit witness, as does a divergent orbit. The large-window construction for both colours in [the local paper](../rigidity/hankel-windows.md#2-a-fixed-exception-supplies-both-labels-on-every-late-scale) works at these caps. For the cycle label the paths from the two representatives to their fixed cycles stay in the cap. The mixed-error criterion contradicts their full column rank. Thus the first estimate implies **noNontrivialCycle**, the second implies **noDivergentOrbit**.

In fact if a fixed bad odd start exists, $S_h(2^n)$ stays at least its reciprocal $s$-power for all late $n$ in the corresponding case. Equations (5) and (6) were derived from bounds on this scalar. One may use those bounds directly to exclude the start. This makes the strength and the limitation of (7) transparent.

For $\beta=3$, absolute summability in (2) shows exactly what survives the cutoff. For each fixed $y$, $U_{n,3}(y)\to0$ by dominated convergence, since an escaping path eventually misses it and a periodic one loses weight. Thus the subtracted part $\sum \min(\theta,U_{n,3}(y))y^{-s}$ tends to zero as well. The mass beyond $2^n$ tends to zero by the growth estimate in the escape proof. Equation (2) gives

$$
 \lim_{n\to\infty}P_{n,3}(2^n,\theta)
 =\sum_{x\text{ odd, escaping}}x^{-s}
     \prod_{j\ge0}\left(\frac{3S^jx}{3S^jx+1}\right)^s .
$$

In particular the escape estimate in (7) remains equivalent to exclusion of a single escaping seed. In the cycle case the inflation factor $(\beta_c/3)^{sn}$ may also charge long transients. No converse is claimed there.

## 4. What the arithmetic actually gives

Put $A=2\sqrt2$, $B=\beta^{3/2}$ in $K=\mathbb Q(\sqrt2,\sqrt\beta)$. Conditioning on the first gap gives a finite cyclic linear system,

$$
 A U_{n+1}(y)-U_{n+1}(2y)=
 B\,{\bf1}_{y\equiv2\bmod3} U_n((2y-1)/3).
 \tag{8}
$$

It computes (1) exactly in the field. Equivalently, separate even and odd total exponents $a_n$. The two rational series then use powers of $1/8$. The even component of $U_n/B^n$ is half its trace under $\sqrt2\mapsto-\sqrt2$, and multiplying the odd component by $A$ makes it rational. Both coefficients are nonnegative. There is no real cancellation hidden by this trace.

**Full-ring mean.** The trit congruence selects one residue per word, so

$$
 3^{-n}\sum_{y\bmod 3^n}U_{n,\beta}(y)
   =\left(\frac{\beta^{3/2}}{3(2\sqrt2-1)}\right)^n .
 \tag{9}
$$

Both ratios are strictly below one. For the larger one, squaring reduces the check to $(381/125)^3<81-36\sqrt2$, which follows from $\sqrt2<99/70$. The range in (3) samples a short positive part of this ring with nonuniform weights.

**At three.** Normalize finite valuations by $v_p(p)=1$. For any place over $3$, $v_3(B)=3/2$. A doubling orbit of units modulo $3^m$ has length $L_m=2\cdot3^{m-1}$. The cyclic denominator is

$$
 A^{L_m}-1=8^{3^{m-1}}-1,
$$

which is a unit at three. Therefore $v_3(U_n(y))\ge3n/2$ by (8). The value vanishes on multiples of three for $n>0$. This choice of exponent avoids the singular trit denominator of the exponent-two law.

**At two.** At any place over two, $v_2(B)=0$, $v_2(A)=3/2$. Expanding (8) backwards replaces the coefficients $(-9)^n4^{J_n}$ in [the reverse expansion](dual-divisibility.md#3-a-dyadic-expansion-and-an-elementary-bound) by $(-B)^n A^{J_n}$ with precisely the same congruence condition. Hence $v_2(U_n(y))\ge(3/2)\lfloor\sqrt n/2\rfloor$ on $1\le y\le2^n$ for large $n$. [Fixed blocks and Evertse](dual-divisibility.md#4-fixed-blocks-remove-every-fixed-square-root-constant) improve $1/2$ to any fixed constant with an ineffective onset. Both valuations pass unchanged as lower bounds to $U_n(y)/y^s$ on the odd columns used in (3), in a further extension if necessary.

**Why the product formula has not closed the estimate.** The factors $8^{3^{m-1}}-1$ can have large prime divisors away from two and three. The local numerator gains are linear in $n$ at three and at least of order $\sqrt n$ at two. The logarithm of the denominator just displayed grows like $3^m$. The two local tests and the contracting mean do not bound the real contribution of a specified positive column. [Controls, interpolation failures and a second construction](pressure-tests.md) test that precise gap.
