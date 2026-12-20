# The missing bound on the other denominator primes

**Status.** Paper reduction for the escape question. The [real witness](trace-rank.md) and [two local gains](dual-divisibility.md) do not supply the required global cost.

## 1. Transfer from ATG and BSD

[ATG, Theorem 2.1 and proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518) compares one minor with its real size and a lower bound from integral divisibility. A high $2$-adic valuation on a rational entry is insufficient for the integer hypothesis. We reconstruct the comparison charging every prime. [Simultaneous comparison, Theorem 1.3 and the matrix case](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L276) uses the local Smith factors, with one law across scales.

The [BSD common quotient](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L705-L732) pays for shared evaluations once. Its [finite-word spectral concentration lemma](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L52894-L52953) needs a second-moment estimate and a rank cap. Here [time separation](trace-rank.md#4-a-square-witness-on-one-sampled-path) supplies many directions deterministically. The analogue of a cheap global restriction family is missing.

## 2. A sufficient estimate on a sampled path

Fix odd $x>0$. Put $\ell=\lfloor\sqrt n\rfloor$, $t=\lfloor\ell/2\rfloor$, $d=\lfloor n/(2\ell)\rfloor$, $m_i=n+i\ell$, $y_j=S^{m_j}x$ for $0\le i,j<d$ and

$$
 J_{ij}=\frac{\rho_{m_i}(y_j)-\rho_{m_i+t}(y_j)}{y_j^2}.
$$

If $x$ escapes, $J=J_n(x)$ tends to $\lambda_x I_d$ in maximum absolute row sum, with $\lambda_x>0$. For each fixed $K>0$ let $q=\lfloor K\sqrt n\rfloor$, $b_i=9^{m_i}4^q$, $B=\operatorname{diag}(b_i)$. The local gains imply that $B^{-1}J$ is integral at $2,3$ eventually, since $y_j\le2^n$ eventually.

For a rational matrix $Q$, let $\Delta(Q)$ be the lcm of reduced denominators of all square minors, including the empty one. Let $\Delta_{>3}$ remove powers of $2,3$. For a prime $p$ with nonzero local Smith factors $p^{a_{p,j}}$ up to units,

$$
 v_p(\Delta(Q))=\sum_j\max(0,-a_{p,j}).
$$

Integral invertible row and column operations preserve the minimum valuation of minors of each size by Cauchy–Binet applied in both directions. On the diagonal the minimum for size $k$ is the sum of the $k$ smallest exponents. Optimize over $k$.

**Open sufficient estimate.** For each fixed positive odd $x$, either two sampled orbit values coincide at distinct dates or there are $C_x$, a sequence $n\to\infty$ and rational $P_n$ with

$$
 \begin{aligned}
 \|P_n-J_n(x)\|_{\infty\to\infty}&=o(1),\\
 v_3((P_n)_{ij})&\ge2m_i,\\
 \min_{ij}v_2((P_n)_{ij})/\sqrt n&\to+\infty,\\
 \log_2\Delta_{>3}(P_n)&\le
        2\log_2 3\sum_i m_i + C_x d\sqrt n .
 \end{aligned}
$$

**Implication.** Suppose $x$ escapes. Choose $2K>C_x$. The first line implies strict diagonal dominance of $P_n$ and a uniform bound $L_x$ on each absolute row sum. Thus

$$
 L_x^d\ \ge\ |\det P_n|\
 \ge\ \frac{\prod_i b_i}{\Delta_{>3}(P_n)}>0 .
$$

Taking binary logarithms contradicts $(2K-C_x)\sqrt n\to\infty$. Every positive integer reaches an odd one, giving **noDivergentOrbit**. The cycle step remains separate. One can permit local errors by replacing the denominator by $\Delta(B^{-1}P_n)$ and dropping the individual valuation conditions, since a nonzero rational determinant of $B^{-1}P_n$ has magnitude at least $1/\Delta(B^{-1}P_n)$.

The criterion with the periodic alternative is equivalent to absence of escape. A proof must construct or bound the approximants using the actual recursion.

## 3. Three tests

* At depth $m$ solving the doubling recurrence involves $4^{2\cdot3^{m-1}}-1$. The bound from clearing these denominators has exponentially many bits. Already $\rho_6(1)$ has a 952-bit reduced denominator. This finite warning proves no asymptotic lower bound on the sampled determinant.
* Cutting the source sum to seeds $\le X$ gives row error at most $2\sum_{x'>X}(x')^{-2}$ on distinct sampled columns. At target $1$, retaining just seed $1$ gives $(9/16)^m(1-(9/16)^t)$ of valuation $-4(m+t)$ at two and $2m$ at three. The periodic seed tests a proposed preservation lemma. Growing cutoffs need a new cancellation proof.
* For a cyclic permutation $U$ take $P=B(B-U)^{-1}=(I-UB^{-1})^{-1}$. Its distance to $I$ in maximum absolute row sum is at most $1/(\min b_i-1)$. The denominator $D=\det(B-U)=\prod_i b_i-1$ is prime to $6$ when $m_i,q\ge1$. The rows have the required local divisibilities and $\Delta_{>3}(P)=\Delta(B^{-1}P)=D$. Complementary minors of the inverse show that all reduced denominators divide $D$, while the two full determinants are $(D+1)/D$ and $1/D$. At each prime of $D$ the matrix $B-U$ has rank exactly $d-1$ modulo that prime, since a principal $(d-1)$-minor is a product of $b_i$'s. One pole direction per prime attains essentially the whole threshold.

Finally, applying simultaneous comparison to an invertible rational $P$ after clearing denominators gives, for scale $s>0$,

$$
 \log\|P\|_F\ge -\frac1s\sum_p\log\left(d^{-1}
       \sum_{j=1}^d p^{-s a_{p,j}}\right).
$$

The clearing term cancels by the product formula. Arithmetic mean dominates geometric mean, so the right side is at most $d^{-1}\log|\det P|$. This is already at most $\log(\|P\|_F/\sqrt d)$ by singular values. Varying the scale at two sites cannot improve this estimate. A genuine saving needs compatible restrictions of the actual recurrence.
