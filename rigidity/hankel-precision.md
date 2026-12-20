# A mixed-error test at a growing width

**Conditional application of the Hankel theorem.** A pointwise entry tolerance of $1/(4N\cdot N!)$ is unattractive when $N$ grows. The following variant tolerates a power of $N$ in total Frobenius norm. The missing step is a *simultaneous* approximation with a small enough rank, denominator and residual. It remains open for both of the finite labels below.

[Local Hankel theorem](hankel-windows.md) · [Fixed-width construction](mixed-rank.md) · [Structured report](handoffs/hankel-precision.json)

## 1. Two determinant tests

Start from any integral binary matrix $A$ of full column rank $N$ over $\mathbb Q$. Let

$$
 A=Z+G+E,\qquad \operatorname{rank}(Z)\le r,\quad
 2^b Z\text{ integral},\quad G\in2^q\mathbb Z^{m\times N},
 \qquad \|E\|_F=\eta .
$$

Here $1\le r\le s<N$, $q\ge1$, $b\ge0$ are integers. Write $k=s+1$. If

$$
 q(k-r)-br>k\log_2\left(\frac{k+\eta}{\sqrt k}\right), \tag{1}
$$

then

$$
 \eta\ \ge\ \sqrt{N-s}\left(\frac{\sqrt s}{N}\right)^{s/(N-s)}. \tag{2}
$$

**Proof.** Use the divisible-minor argument of [ATG Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L516). Every $k$-minor of $A-E=Z+G$ is a multiple of $2^{q(k-r)-br}$ by multilinearity. The corresponding square block has Frobenius norm at most $k+\eta$. Hadamard’s inequality and the arithmetic-geometric mean bound the absolute determinant by $((k+\eta)/\sqrt k)^k$. All such minors vanish under (1), so $\operatorname{rank}(A-E)\le s$.

Now select $N$ rows giving a nonsingular square block $B$ of $A$, and denote the restriction of $E$ by $F$. In an orthonormal basis of the domain choose $N-s$ vectors in the kernel of $B-F$. The sum of the squared lengths of their images under $B$ is at most $\eta^2$. The other $s$ squared lengths sum to at most $\|B\|_F^2\le N^2$. Integrality and Hadamard give

$$
 1\le |\det B|\le
 \left(\frac{N}{\sqrt s}\right)^s
 \left(\frac{\eta}{\sqrt{N-s}}\right)^{N-s}.
$$

Rearrange to obtain (2). The second test uses the target’s integer volume, with no condition number as input.

## 2. Explicit thresholds for the two finite labels

Take dyadic $X\ge512$, $N=X/32$, and the Hankel matrix of either $b_L$ or $c_L$ in [§3 of the local paper](hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). Here $L\ge3X$. For each of the two questions the following would suffice for arbitrarily large dyadic $X$.

$$
 \boxed{
 r\le N/16,\qquad b\le q,\qquad
 q\ge4\log_2 N+4,\qquad
 \eta\le \tfrac12 N^{1/3}.
 }
$$

Use $s=N/4$. Then $q(k-r)-br\ge q(k-2r)>qk/2$. Since $\eta\le k$, (1) holds. Equation (2) would give $\eta\ge(\sqrt3/2)2^{-1/3}N^{1/3}>\tfrac12N^{1/3}$. Therefore the target cannot have full column rank.

For $c_{3X}$, the rank defect on a subsequence would rule out **all nontrivial cycles**. For $b_L$, where the cap may depend on the octave, it would rule out **all unbounded orbits**. Conversely, either desired conclusion makes its corresponding approximation possible with an all-ones matrix for the caps specified in the local paper. The criterion does not reduce the logical strength of the conjecture.

A useful limit follows by taking $s=4r$ under the same conditions on $b,q$. For $r=o(N/\log N)$ the right side of (2) is $(1-o(1))\sqrt N$. This gives a residual obstruction at that scale. Indeed if $\eta\le\sqrt N$, then $(k+\eta)/\sqrt k\le2\sqrt N$ and $q(k-r)-br\ge q(k-2r)>qk/2$, so (1) still holds.

## 3. What to try and where it fails

For the cycle label a candidate method is to use the finite graph’s first return or exit operator. The table $c_L(n+j)$ keeps the initial argument $n+j$. A restriction on the number of terminal cycles does **not** bound this matrix rank. For a two-colour terminal set one can have full rank. For example, the exact finite $3x-1$ control at $X=4096$, $L=3X$ has only two output bits and rank 128. Even within $3x+1$, $b_{3X}$ always has full rank at these scales. Any compression based only on the number of outputs should be rejected.

The next candidate is a low-rank integer approximation to the matrix of walks or their generating functions *after* summing successful clocks. A bound for a single clock does not bound the rank of the sum without a common small row or column space. If one tries the scalar $z^{\tau}$ for first-hitting time $\tau$, a dyadic $z$ with $z-1\in2^q\mathbb Z$ must itself be an integer and cannot have $0<|z|<1$. Replacing it by $1/(1+2^q)$ introduces an odd denominator at every step. Such terms are outside the stated dyadic grid until one accounts for clearing all denominators and the associated real growth.

A simple norm check illustrates why an almost-all estimate by itself is inadequate. Replacing a single bad label in the central interval $I$ by 1 changes exactly $N$ entries of the Hankel matrix, because all $N$ shifts see that input. The Frobenius error is $\sqrt N$. The allowed residual in the explicit test is smaller. A proof needs additional information about those entries. The escape-cap obstruction in the local theorem rules out every fixed linear cap even before this test.
