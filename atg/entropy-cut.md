# A Gaussian lower bound for irregular supports

**Status.** Paper derivation for independent review. The geometric inputs are [OpenAI, *Arithmetic tensor geometry*, Lemma 3.2, Corollary 4.1 and Theorem 4.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L699-L886). The chamber construction comes from [Appendix A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7191-L7372). The argument below replaces its group digits by finite-source encoding and an exact deletion step. I make no priority claim. This is an ordinary spectral bound, with no arithmetic error terms. Its [Collatz test](orbit-records.md) separates the lower bound proved here from the upper bound still needed.

## Statement

Let $T\ne0$ be a tensor over any field, with fixed finite basis support $C\subseteq\prod_{i=1}^s A_i$. Allow arbitrary nonzero coefficients on $C$. Let $X$ have law $p$ on $C$. Require that $p$ maximize the joint Shannon entropy among laws on $C$ with the same individual coordinate marginals. This includes the uniform law and every law when one coordinate identifies the entire word. It also includes positive laws proportional to a product of individual weights on $C$ by nonnegativity of relative entropy.

For any ordinary spectral system $H$ on a whole Euclidean flat and any placement $x=(x_i)$, one has the following lower bound in bits. For standard Gaussian $g$, put $S_t(g)=\{i:g\cdot x_i>t\}$. Write $h$ for Shannon entropy and $I$ for mutual information.

$$
\boxed{\quad H(T;x)\ \ge\
\frac{\sqrt{2\pi}}{2}\mathbb E_g\int_{\mathbb R}
 I_p(X_{S_t(g)};X_{S_t(g)^c})\,dt .\quad} \tag{1}
$$

For a uniform affine abelian code with indicator coefficients, equality follows from [A, Theorem A.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7023-L7044) since every projection is uniform on its image. For irregular support, replacing mutual information by log cut rank would be false in general. For a full $2\times2$ support and a rank-one all-ones matrix, an arbitrary law concentrated on the main diagonal would also make (1) false. This explains why one cannot freely reweight the support.

## Proof

### 1. Isolate a large source by local projections

Choose joint types $q_n$ on $C$ with denominator $n$ and $q_n\to p$. Let $C_n\subseteq C^n$ contain all words whose **individual** coordinate sequences have the marginals of $q_n$. Projecting onto these marginal types in $T^{\otimes n}$ is local. Call the result $T_n$. Its support size $m_n=|C_n|$ satisfies

$$
\log_2m_n=n h(p)+o(n).
$$

Indeed the joint type $q_n$ alone has at least $(n+1)^{-|C|}2^{nh(q_n)}$ words by the multinomial bounds. There are at most $(n+1)^{|C|}$ joint types. Compactness and continuity imply the upper estimate, since every limiting type has the required marginals. Strict concavity gives uniqueness of the entropy maximum. For any fixed neighborhood of $p$, the types outside it have entropy bounded below the maximum by a fixed positive gap for all sufficiently large $n$. Consequently a fraction $1-o(1)$ of $C_n$ has joint type arbitrarily close to $p$.

This order of operations matters. Projecting directly onto an arbitrary joint type need not be a product of local linear maps.

### 2. Encode each projected order and delete collisions

Take any finite list of coordinate orders. For one order let $B_i$ be the predecessors of $i$ and define $a_i=h(X_i\mid X_{B_i})$. Given $\epsilon>0$, there are encoders $f_i$ reading only the $i$th sequence, of at most $\lceil n(a_i+\epsilon)\rceil$ bits each, whose joint decoder recovers a fraction $1-o(1)$ of $C_n$.

To see this, take a sufficiently small fixed neighborhood of $p$. For each given prefix in the coordinate order, at most

$$
(n+1)^{O(1)}2^{n(a_i+\epsilon/3)}
$$

possible $i$th sequences extend it to a word in that neighborhood. Count conditional types for the marginal on $B_i\cup\{i\}$ and use continuity of conditional entropy. Assign each $i$th sequence independently to a uniform bin of the specified length. Given a decoded prefix, accept the unique eligible sequence in its bin when there is one. Give every failure a fixed output so the decoder is a total function into $C_n$. The union bound for collisions with the true prefix, then the preceding atypical fraction bound, prove the assertion. Choose one collection of encoders with $o(m_n)$ bad words over the entire finite list. This elementary argument uses the principle of [Slepian–Wolf distributed coding](https://doi.org/10.1109/TIT.1973.1055037).

The following step upgrades approximate decoding to an **exact tensor restriction**. Each order has one output register labeled by its decoded word. A good word writes the same true word at every output. A bad input may write a mixed tuple. At the first output delete every label written there by a bad input and every label that is itself a bad input. At most twice the number of bad inputs disappear from the true diagonal. No bad tuple survives. Forget all auxiliary registers by the all-ones covectors and rescale at one output to cancel the nonzero coefficients on the surviving diagonal. Its length $m'_n$ is at least $m_n-o(m_n)$. This deletion is decisive. Merely knowing that the decoder has small average error would leave possible interference between tensor entries.

### 3. Move the copies and pay for the codes

Suppose the ambient dimension is positive. Choose a centrally symmetric zonotope $Z$ whose normal chambers refine all coordinate orders by decreasing $g\cdot x_i$. Take the Minkowski sum of the symmetric segments in the nonzero directions $x_i-x_j$ and all coordinate directions. Dilate so that $h_Z(g)=\max_{v\in V}g\cdot v>\max_i|g\cdot x_i|$ for $g\ne0$, where $V$ denotes its vertices. Each generic $g$ exposes one $v$, with chamber $\Gamma_v$. Break ties at coincident sites by a fixed order. Let $a_i^v$ be the rates in Step 2 for this chamber. They sum to $h(p)$.

For $t>0$, duplicate each symbol of $T_n$ at all positions $x_i+tV$, keeping its coefficient only once. Its value is at most

$$
n H(T;x)+t\,\Delta(V)\log_2m_n. \tag{2}
$$

For clarity, split the placement into two lists, one repeating $x_i$ at every copy and one placing all the symbols of copy $v$ at $tv$. At the first placement local duplication is reversible on this tensor. At the second each vertex knows the whole word, giving an $m_n$-diagonal after local relabeling and a nonzero rescaling for each word at one vertex. To bound the sum of placements even for an inhomogeneous system, apply joint convexity with weights $1-1/b,1/b$ to the first placement dilated by $b/(b-1)$ and the second by $b$. Take $b\to\infty$ using continuity and exact homogeneity on diagonals. This proves (2) without assuming superadditivity under duplication.

Each separate code $f_i^v$ is readable on the whole set $x_i+tV$. Copy it to $(t+1)v$ by Corollary 4.1. Its per-bit price is at most

$$
D_{iv}(t)=\Delta((x_i+tV)\cup\{(t+1)v\})-\Delta(x_i+tV).
$$

Compute every decoder at its own output, then make the deletion of Step 2. Applying the diagonal law gives

$$
(t+1)\Delta(V)\log_2m'_n
\le nH(T;x)+t\Delta(V)\log_2m_n+
\sum_{i,v}\lceil n(a_i^v+\epsilon)\rceil D_{iv}(t).
$$

Divide by $n$, first let $n\to\infty$ at fixed $t,\epsilon$, then send $\epsilon\downarrow0$. The resulting inequality is valid at every fixed $t$. The Gaussian formula for $D_{iv}(t)$ has integrand

$$
\big[t(g\cdot v-h_Z(g))+g\cdot(v-x_i)\big]_+ .
$$

Off $\Gamma_v$ it tends to zero almost surely as $t\to\infty$. On $\Gamma_v$ it equals $h_Z(g)-g\cdot x_i$. It is dominated by $\|g\|\|v-x_i\|$. Dominated convergence and the entropy chain rule cancel the common $\Delta(V) h(p)$ term, giving

$$
H(T;x)\ge\sqrt{2\pi}\,\mathbb E_g
\sum_i h(X_i\mid X_{B_i(g)})\,g\cdot x_i .
$$

Add the expressions for $g$ and $-g$ and divide by two. At each threshold the sum of conditional increments above it is $h(X_{S_t})$, and the reversed order contributes $h(X_{S_t^c})$. Subtract $h(X)$ for the interval between the extreme projections. This gives (1). In dimension zero both sides vanish. ∎
