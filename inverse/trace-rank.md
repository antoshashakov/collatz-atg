# One escaping odd integer would force a large real matrix rank

**Status.** Paper argument, unformalized. The criterion in §5 is open. This studies the divergence step only. A trajectory entering any cycle, including a nontrivial one, loses all its weight in this construction.

## 1. Objects and motivation

For odd positive $x$, let $e(x)=v_2(3x+1)$, $Sx=(3x+1)/2^{e(x)}$, $w(x)=3x/(3x+1)$ and $W_n(x)=\prod_{j=0}^{n-1}w(S^jx)$. Let $M=\sum_{x>0,\ x\text{ odd}}x^{-2}=\pi^2/8$. For independent positive gaps $e_j$ with $\Pr(e_j=t)=3\cdot4^{-t}$ put $s_j=e_1+\cdots+e_j$ and define a rational periodic function

$$
 \rho_n(y)=3^n\Pr\left(y\equiv
  \sum_{j=1}^n3^{j-1}2^{-s_j}\pmod {3^n}\right),
 \qquad \rho_0=1 .
$$

This tilt is essential. A preimage of odd $y$ at gap $t$ is $x=(2^t y-1)/3$ when integral. It is odd and positive. The displayed congruence tests all successive divisions by $3$ in reverse chronological order. At each preimage the mass multiplier is

$$
 \frac{9}{4^t y^2}=\frac{w(x)^2}{x^2}.
$$

Consequently the real, positive columns of the trit distribution have the exact interpretation

$$
 z_n(y)=\frac{\rho_n(y)}{y^2}
 =\sum_{S^n x=y}\frac{W_n(x)^2}{x^2},
 \qquad \|z_n\|_1\le M .
 \tag{1}
$$

All vectors in (1) are indexed by positive odd integers. Set $D_n=\rho_{n+1}-\rho_n$, $a_n=z_{n+1}-z_n$. For $1\le d\le n/2$ let $A_{n,d}$ have rows $a_{n+i}$ for $0\le i<d$, restricted to odd $1\le y\le 2^n$.

**Why first differences?** One escaping seed should produce many independent shifts of positive mass. First differences preserve that signal while killing every parent-fibre average modulo $3^n$. This permits [a separate local argument at 2 and 3](dual-divisibility.md). It also makes the sign-sensitive comparison of positive and negative columns meaningful. The [sources](sources.md) distinguish the prior tilted law and inverse-tree observations from the time-shift argument here.

## 2. Reciprocal summability for an individual path

The shortcut map $T$ takes even $t$ to $t/2$ and odd $t$ to $(3t+1)/2$. Any finite segment of pairwise distinct $T$-iterates contains $O(B^\beta)$ values in $[1,B]$ for some absolute $\beta<1$, uniformly in the segment. The same estimate holds for an infinite distinct path.

Take $B=2^b$. Discard at most the last $b$ entries of a finite segment. Length-$b$ parity strings are in bijection with residues modulo $2^b$. Indeed adding $2^{b-1}$ preserves the first $b-1$ bits by iteration, then flips the next bit because the remaining difference is an odd power of $3$ (possibly $3^0$). At most $2^{bH_2(3/5)}$ residues have more than $3b/5$ odd bits, by the binomial bound with binary entropy $H_2$. All other starts in $[1,B]$ have

$$
 T^b(t)\le 3^{3b/5}+(3/2)^b-1 .
$$

The multiplicative term follows from the odd count and each additive $1/2$ is multiplied by at most $3/2$ per remaining step. The shifted images are distinct along the segment. Both exponential bases and $2^{H_2(3/5)}$ are below $2$. Rounding $B$ up to a power of two proves the assertion. Summing in dyadic shells gives

$$
 \sum_{\text{segment values }t>B}t^{-1}\ll B^{\beta-1}.
 \tag{2}
$$

In a nonrepeating odd orbit all intermediate shortcut values are distinct too, since repeated values force eventual periodicity. Thus $W_\infty(x)=\lim_n W_n(x)$ is positive on every escaping path by $\log(1+1/(3t))\le 1/(3t)$ and (2). It vanishes on each eventually periodic path. These are the only possibilities for a deterministic map of positive integers.

The cutoff costs little. From $S^j x\le (3/2)^j(x+1)-1$, the $\ell^1$ mass of $z_j$ beyond $2^n$ is $O(((3/2)^{3/2}/2)^n)$ uniformly in $n\le j\le n+d$. For each fixed finite set of seeds it eventually costs exactly zero.

## 3. The rank dichotomy

**Theorem.** The following hold for the matrices above.

1. In the absence of any escaping orbit, $\|A_{n,d}\|_F^2=o(d)$ uniformly in $1\le d\le n/2$.
2. If one escaping orbit exists then for each fixed $d$ the least singular value stays bounded below by a positive constant depending on $d$. For all sufficiently large $n$ and all $1\le d\le n/2$, there exist constants $c,\eta>0$ independent of $n,d$ such that every real matrix $R$ of the same shape with $\operatorname{rank}R\le c d$ satisfies $\|A_{n,d}-R\|_F^2\ge\eta d$.

*Proof.* In the first case, dominated convergence in (1) gives $\|z_n\|_1\to0$.

For the second case partition escaping odd seeds into components $C$ by intersection of their forward paths. Fix a ray $y_{C,j}$, $j\ge0$, in each component. For $x\in C$ define its phase $h(x)=j-k$ whenever $S^kx=y_{C,j}$. The definition is independent of the meeting because the ray is injective. Set

$$
 b_{C,h}=\sum_{x\in C,\ h(x)=h}x^{-2} W_\infty(x)^2,\qquad
 u_{C,h}=b_{C,h-1}-b_{C,h}.
$$

The arrays on the disjoint union of integer lines have $\|b\|_1\le M$ and $\|u\|_1\le 2M$. With one escaping seed $b\ne0$, hence $U=\|u\|_2>0$ because a constant summable sequence on a line vanishes.

Write $L$ for the bilateral shift $L b(C,h)=b(C,h-1)$. The ideal rows are $L^i u$, $0\le i<d$. For fixed $d$ their Gram matrix is positive definite. In Fourier coordinates its quadratic form on a vector $r$ is

$$
 \int_0^{2\pi}\left|\sum_j r_j e^{\mathrm i j\theta}\right|^2
 |1-e^{i\theta}|^2 \sum_C
 \left|\sum_h b_{C,h}e^{ih\theta}\right|^2
 \frac{d\theta}{2\pi}.
 \tag{3}
$$

A nonzero component has positive Fourier value at zero, hence nonzero values on an interval. A nonzero polynomial cannot vanish on an interval. The operator norm of the ideal row matrix is at most $2M$ by the same formula.

For clarity on the limits, restrict (1) to seeds $x\le X$. Omitting the others incurs row error at most $2\sum_{x>X}x^{-2}$ in $\ell^2$, uniformly in time. Among the finitely many retained seeds, all preperiodic contributions tend uniformly to zero for times $\ge n$. The escaping weights converge uniformly to their limits for such times. Once their meeting times have passed, distinct labels $(C,h+i)$ carrying these rows occupy distinct columns $y_{C,n+h+i}$. All are below $2^n$ for sufficiently large $n$ by the cutoff estimate. Thus the rows of the truncated ideal shift matrix agree up to $o_X(1)$ per row with these physical rows after an isometric relabelling of the used columns. This proves convergence to (3) for fixed $d$ by letting $X\to\infty$.

For growing $d$, choose $X$ once so the truncated difference has norm at least $3U/4$ and the combined physical error per row is at most $U/4$ for large $n$. The truncated ideal matrix $B$ still has operator norm at most $2M$ and $\|B\|_F^2\ge9dU^2/16$. Projection onto the row space of $R$ can capture at most $4M^2\operatorname{rank}R$ of this squared norm. If $\operatorname{rank}R\le U^2d/(64M^2)$, the residual norm is at least $U\sqrt{d/2}$, so the physical residual is at least $(1/\sqrt2-1/4)U\sqrt d$. This proves the claim. $\square$

## 4. A square witness on one sampled path

Let $\ell=\lfloor\sqrt n\rfloor$, $d=\lfloor n/(2\ell)\rfloor$ and $m_i=n+i\ell$, $0\le i<d$. For a **fixed** odd seed $x$ set

$$
 H_n(x)_{ij}=\frac{D_{m_i}(S^{m_j}x)}{(S^{m_j}x)^2}.
 \tag{4}
$$

Repeated columns are allowed. For fixed $x$ the growth bound puts all these columns below $2^n$ eventually.

**Corollary.** If there is an escaping path, some fixed positive odd $x$ and real $\lambda\ne0$ satisfy

$$
 \max_i\sum_j|H_n(x)_{ij}-\lambda\,{\bf1}_{i=j}|\longrightarrow0.
 \tag{5}
$$

*Proof.* Pick a component carrying nonzero $b$. There is $h$ with $b_{C,h}>0$ and $u_{C,h}\ne0$. Otherwise a positive entry would propagate with the same value indefinitely to the left, contradicting summability. Take $x$ of that phase and $\lambda=u_{C,h}$. Restrict the **source** seeds in (1) to $x'\le X$ for fixed $X\ge x$. After their meeting times, all contributions of escaping seeds to the sampled columns lie on the diagonal when $\ell$ exceeds the finite range of the relevant phase differences plus one. The surviving diagonal converges uniformly in the rows to the truncated $u_{C,h}$. Preperiodic seeds never meet the chosen path. The columns are distinct, so the discarded mass costs at most $2\sum_{x'>X}(x')^{-2}$ in each row sum. Let $X\to\infty$. $\square$

This witness avoids an exponentially wide upper-bound problem. It suffices to control a $d$ by $d$ rational table per fixed seed. The maxima are over its $d$ rows. For the escaping seed, all sufficiently accurate approximations in this norm are strictly diagonally dominant and invertible, regardless of how slowly the error tends to zero.

A useful variant works for **each** escaping seed. Let $t=\lfloor\ell/2\rfloor$ and replace $D_{m_i}$ by $\rho_{m_i}-\rho_{m_i+t}$ in (4), writing $J_n(x)$ for this matrix. The second term samples phases displaced by $t$ from the grid $\ell\mathbb Z$. For fixed $X$ it eventually misses all sampled columns. The first term leaves $b_{C,h(x)}$ on the diagonal. The proof above gives

$$
 \|J_n(x)-b_{C,h(x)}I_d\|_{\infty\to\infty}\to0,
 \qquad b_{C,h(x)}\ge W_\infty(x)^2/x^2>0 .
 \tag{6}
$$

Here the operator norm is the maximum absolute row sum. Both [local bounds](dual-divisibility.md) pass to this new table by telescoping differences. We use this version in the [height test](height.md).

## 5. What a comparison theorem must do

For one fixed $d$, rational or real rank $<d$ approximations with error $o(1)$ along any $n\to\infty$ would exclude every escaping seed. For varying $d\to\infty$, rank $o(d)$ and squared Frobenius error $o(d)$ suffice. Both imply **noDivergentOrbit**, since every positive integer reaches an odd integer. Conversely, if all orbits are eventually periodic then $R=0$ works. The approximation criterion alone therefore reformulates the open problem.

The [arithmetic opportunity](height.md) inserts a determinant obstruction, motivated by the rank comparison in [ATG, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518). It asks for a construction at bounded denominator cost. Counting global frequencies, estimating the average over the full trit ring, and treating all rows as one common residue supply no such construction. The first test is to measure how much $2$-adic divisibility survives a physically motivated truncation. The [exact certificate](certificate.json) records its failure.
