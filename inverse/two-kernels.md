# Charging the two kernel lattices

**Paper theorem.** In the [mixed approximation problem](mixed-volume.md), finite precision can give a stronger threshold than truncation alone. At rank $N/16$ and grid exponent at most $4\log_2 N+4$, even if the divisible error has unbounded real size, $\eta\le(4/5)N^{7/16}$ suffices when $q\ge4\log_2 N+4$. This uses both primitive kernel lattices of the **same** square block of $Z+G$. A smaller denominator or more precision can improve the exponent further.

[Rank obstruction](../rigidity/hankel-windows.md) · [Other precision regimes](mixed-volume.md) · [Controls](volume-controls.md) · [Replay](volume.py) · [Report](handoffs/two-kernels.json)

## 1. A finite inequality

Assume the [hypotheses and joint denominator convention](mixed-volume.md#1-hypotheses-and-arithmetic-cost). Use an odd $N$-minor of $H$ and work on these same rows throughout, abbreviating the restrictions by $H,U,E$ with $U=Z+G=H-E$. Put

$$
 \|H\|_F\le B,\qquad \|U\|_F\le A,\qquad
 s=\operatorname{rank} U,\qquad
 \delta_s=2^{q(s-r)_+}/C.
$$

Here $C$ clears every minor of $Z$ and $x_+=\max(0,x)$. If $0<s<N$, then

$$
 \boxed{\quad \eta^2\ \ge\ (N-s)
 \max\left\{
  \left(\frac{\sqrt s}{B}\right)^{2s/(N-s)},
  \left[\delta_s\left(\frac{\sqrt s}{A}\right)^s\right]^{1/(N-s)}
 \right\}.\quad} \tag{1}
$$

At $s=0$ use $\eta^2\ge N$. At $s=N$ one must have $\delta_N\le(A/\sqrt N)^N$. Thus this is a finite test even when $s$ is unknown. The initial $\eta$ can bound the full rectangular error.

### The real volume

In an orthonormal basis containing a basis for the kernel of $U$, the images under $H$ of the $N-s$ kernel vectors have squared norms summing to at most $\eta^2$. The other $s$ images use at most $B^2$. Hadamard, arithmetic-geometric mean and $|\det H|\ge1$ give the first term in (1). This is the second step of the [original test](../rigidity/hankel-precision.md#1-two-determinant-tests).

### The two arithmetic heights

For the right kernel lattice $\Lambda_R=\ker U\cap\mathbb Z^N$, let $V_R$ denote the Euclidean covolume in its real span. Define $\Lambda_L,V_L$ with $U^\top$. The [BSD preprint's discussion of the height of vanishing sections](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L744-L770) gives this interpretation for one rational plane. Here there is an independent contribution from the transpose.

For an integer basis matrix $K$ of $\Lambda_R$ the matrix $HK=EK$ has integer entries and rank $N-s$. Its column volume is at least one by Cauchy–Binet. Write $K=QR$ with orthonormal columns of $Q$. Then $|\det R|=V_R$, and the product of singular values of $EQ$ is at most $(\eta/\sqrt{N-s})^{N-s}$. Apply the same argument to the transpose to obtain

$$
 V_L,\ V_R\ \ge\ (\sqrt{N-s}/\eta)^{N-s}. \tag{2}
$$

### Coupling the two heights through a single exterior power

The matrix $M=\bigwedge^s U$ of all $s$-minors has rank one. Its columns span the exterior line of the image of $U$, and its rows the exterior line of the image of $U^\top$. The primitive integer vector $x$ on the first line has norm $V_L$. Indeed the saturated lattice $\Lambda_L$ admits a basis extendible to a unimodular matrix by Smith normal form. Its wedge has coprime integer coordinates by expansion of the unimodular determinant. The Hodge star permutes these coordinates up to signs, preserves the norm and gives the line of the orthogonal complement, as asserted. Likewise the primitive vector $y$ on the row line has norm $V_R$.

Write $M=\mu xy^\top$. Expansion of each minor of $Z+G$ along the selected $Z$ columns gives entries in $\delta_s\mathbb Z$. Since the products $x_i y_j$ have gcd one, $\mu$ is an integer linear combination of those entries and hence $|\mu|\ge\delta_s$. The single nonzero singular value of $M$ is the product of the $s$ nonzero singular values of $U$. Consequently

$$
 \delta_s V_L V_R\ \le\ \|M\|_F\ \le\ (A/\sqrt s)^s. \tag{3}
$$

Insert (2) to obtain the second term in (1). Equation (3) is stronger than just discarding the two factors $V_L,V_R$ in [ATG's divisible-minor argument](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L487-L516). That argument in its original setting also uses a well-conditioned identity block. Here the two heights control an arbitrary integer target.

## 2. A closed threshold for binary targets

Let $N\ge16$, $1\le r\le N/16$, $2^b Z$ integral, $0\le b\le q$, $q\ge4\log_2 N$. For $H$ binary put

$$
 \rho=\frac{(q+b)r}{N(q+\tfrac12\log_2 N)},\quad
 c(x)=\sqrt{1-x}\ x^{x/(2(1-x))},\quad
 a(x)=\tfrac12-\frac{x}{2(1-x)} .
$$

Then

$$
                 \boxed{\eta\ge c(\rho) N^{a(\rho)}.} \tag{4}
$$

One may lower the precision $q$ to any proved exponent still meeting the hypotheses. One may also replace $br$ in the numerator $(q+b)r$ by $\log_2 C$ if $C\le2^{br}$ clears every minor. The proof uses only the latter bound on the denominator.

**Proof.** Suppose $\eta\le\sqrt N$ since otherwise the result is immediate. Use $A=(5/4)N,B=N$. Set $s_0=\rho N$, so $8/9\le s_0\le N/8$. The first term of (1) including its prefactor decreases on $(0,N)$ since its logarithmic derivative is $N\ln(s/B^2)/(N-s)^2$. Its value at $s_0$ is the square of the right side of (4).

In the second term replace $\delta_s$ by the lower bound $2^{qs-(q+b)r}$. Its logarithmic derivative, including the prefactor and multiplied by $(N-s)^2/N$, becomes

$$
 \big(q-(q+b)r/N\big)\ln2
     +\tfrac12\ln s-\ln A-\frac{N-s}{2N}.
$$

This is positive on $[s_0,N)$ since $q-(q+b)r/N\ge(7/8)q$, $s_0\ge8/9$, $q\ge4\log_2 N$ and $N\ge16$. At $s=s_0$ the lower bound on $\delta_s$ is $N^{-s_0/2}$. Thus the second term there dominates the first, because $4\sqrt\rho/5\ge\rho$. This covers both ranges of $s$. The full-rank endpoint $s=N$ is impossible by (3), as $2^{q-(q+b)r/N}>(5/4)\sqrt N$.

The function $c$ decreases on $(0,1)$ by logarithmic differentiation. Since $\rho\le1/8$, this gives at least $c(1/8)N^{3/7}>(4/5)N^{3/7}$. Fix now $L_0=\log_2 N$ and suppose $b\le4L_0+4\le q$. For dyadic $N$ we may use $q_0=4L_0+4$ itself. Then $\rho\le(L_0+1)/(9L_0+8)$, so $a(\rho)\ge7/16-1/(128L_0+112)$. The exact comparison $c(1/8)2^{-1/128}>4/5$ follows on raising to power 896. Hence

$$
 \boxed{\quad b\le4\log_2 N+4\le q,\quad
 \eta\le(4/5)N^{7/16}\quad\Longrightarrow\quad
 \operatorname{rank}_{\mathbb F_2} H<N.\quad} \tag{5}
$$

The restriction on $b$ matters. The controls with $q=b$ growing much faster than $\log N$ exclude a uniform exponent above $3/7$ in the general binary class. When $b=o(q)$ and $q/\log N\to\infty$, (4) gives exponent at least $7/15-o(1)$, also attained in that class. The [fixed-grid construction](fixed-grid-sharpness.md) attains $7/16$ for $b=q=4\log_2 N+4$. Stronger exponents for the Hankel subclass remain open.

## 3. Applying it after consecutive differences

The same calculation works with $B=\sqrt N R$ for $5/4\le R\le\sqrt N$ and $A=(5/4)B$ if $\eta\le B/4$. Replace $\tfrac12\log_2 N$ in the definition of $\rho$ by $\log_2 R$. The conclusion is

$$
 \eta\ge c(\rho)\sqrt N R^{-\rho/(1-\rho)} .
$$

Indeed at $s_0$ the lower bound on $\delta_s$ is $R^{-s_0}$. The same derivative signs hold and the endpoint contradiction is at least as strong. The energy and norm conditions refer to the transformed array.

For an actual dyadic overlap at $X=2^k$, use the [consecutive-difference calculation](mixed-volume.md#4-a-gain-from-the-actual-shifts) at a cap $L\ge X\sqrt k$ or without a cap. Under its stated external synchronization input one can choose $R=C_0\sqrt N/k^{1/4}$ for a constant $C_0>0$, for all sufficiently large $k$. The error on the transformed matrix is at most $2\eta$ in terms of the original $\eta$. If $\eta>\sqrt N$ the desired asymptotic lower bounds already hold. Otherwise $2\eta\le B/4$ eventually. In the regime of (5) choose $q_0=4\log_2 N+4$, $b=q_0$, $r=N/16$ as upper budgets where appropriate. Writing $x=\log_2 R$, the exponent subtracted from $\tfrac12\log_2 N$ is at most

$$
 \frac{q_0 x}{7q_0+8x}
   =\frac{\log_2 N}{16}-\frac{7}{256}\log_2 k+O(1),
$$

by substitution of $x=\tfrac12\log_2 N-\tfrac14\log_2 k+O(1)$. Thus the original error must satisfy

$$
                            \eta\gg N^{7/16} k^{7/256}.
$$

The explicit finite test (1) uses no synchronization estimate.

## 4. Exact task left

The [Lean targets](../lean/ATG/Targets.lean) require a rank defect on arbitrarily large windows, with $L=3X$ for the cycle label there and chosen $L\ge3X$ for the stay label. A decomposition meeting (5) or violating (1) for every possible $s$ proves that defect over $\mathbb F_2$. With the true reaches-one label it proves both steps. The [rank-$N/16$ copied columns](../research/anchors.md) yield $O(N/k^{1/4})$ error under the high-cap assumptions. Even the integral bound $\eta^2<N-r$ is beyond that estimate. No orientation of the two kernel lattices changes this fact. The constructions and tests in [the controls](volume-controls.md) separate the arithmetic threshold from the still missing upper construction.
