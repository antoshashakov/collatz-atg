# From one exception to many additive tensors

[Trace lemma](cyclic-transfer.md) · [First exception without distribution assumptions](first-exception.md) · [Handoff](handoffs/isolation.json) · [Test](../checks/trace.py)

**Status.** Conditional paper implication. This route combines a specific external pointwise-to-many theorem with ATG. It does not assume that a random integer is representative of every orbit. Its missing estimate is a strict upper bound on the cost of approximating an array of actual labels.

## Input and provenance

Let $a$ be any of the three binary labels in [the first-exception construction](first-exception.md). Each is invariant for the shortcut and is zero at 1. Assume the following **isolation implication** for the chosen label.

> If $a$ is nonconstant, then for every $\delta>0$ some $\sigma>0$ works on every sufficiently large octave $[X,2X)$. There are at least $X^{1-\delta}$ even centers $m$ with $a(m)=1$ and $a(m+s)=0$ for every integer $0<|s|\le X^\sigma$.

This is a specialization to grade zero and one orientation of [Hart, *Isolated Collatz outcomes and first contact at 8*, Part I p. 2 and Part V](https://principia-math.com/api/ws/files/8719fe13f8cd7ec5f88c47ad8982af63), [note n-045e04628d](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-045e04628d). It is a paper input. It invokes [rStation 355 v1, C1356–C1357](https://rstation.ai/problems/collatz/papers/355/v1) on a continuous grid and further arithmetic estimates, including [n-3282748756](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3282748756). C1357(2) by itself assumes a density and concerns a pair. A law for a fixed pair alone does not imply the growing punctured interval. Readers who do not accept the paper input can take the displayed implication as the hypothesis of every result below.

## One fixed measurement at each scale

Take $X=2^j$, $n=\lfloor\sqrt j\rfloor$, $N=2^n$. All indices below belong to $[0,N)$ and the octave is large enough for positivity. Measure

$$
 B_m(i,j',k)=\sum_{\ell=0}^2 a(m+i+j'+k-\ell N).
$$

All physical arguments lie between $m-2N$ and $m+3N-3$. The measurement is the same for every even center at this scale. When $m$ is isolated, $3N\le X^\sigma$ eventually, and

$$
                  B_m(i,j',k)=\mathbf1_{i+j'+k=0\bmod N}=C_N(i,j',k).
$$

Indeed exactly one of $0,N,2N$ equals the sum if the sum vanishes modulo $N$. On this table all single-leg and pair marginals of the uniform support distribution are uniform. A joint test still sees the full additive relation. Translating the impulse only permutes the relation if the translated offsets remain within the three wraps. The arithmetic content here is the **occurrence and frequency** of isolated labels, not identification of the center from a permutation-invariant cost.

## An upper estimate that would suffice

Fix some $\eta,\kappa>0$. On an unbounded sequence of these octaves, outside at most $O(X^{1-\kappa})$ even centers, ask for one of the following certificates at each center. The choice may depend on the center.

* **Two errors.** Write $B_m=Z+G+E$ with $2^b Z$ integral, $G\in 2^q\mathbb Z$ entrywise, $b\ge0$, $q\ge1$ integers. Require $(n+b)/q=o(1)$ and $\|E\|_F/N=o(1)$, uniformly on the tested centers. An alternative is $b/q=o(1)$ and $\|E\|_F/\sqrt N=o(1)$.
* **Correlation.** If $B_m\ne0$, produce a complex tensor $Z\ne0$ with squared Frobenius cosine with $B_m$ at least $N^{-\eta/3}$. Accept a zero table without a certificate.

In both nontrivial cases require a representation of $Z$ by a sum of wire networks, with weighted lengths $w_\ell$, satisfying

$$
                \tfrac32 \log_2\sum_\ell 2^{\,2w_\ell/3}
                          \ \le\ (3/2-\eta)n . \tag{U}
$$

The zero sum has value $-\infty$. More generally any upper bound of this size on the planar supremum works. For a mean-square version of the first test, it suffices to have $\sum_m\|E_m\|_F^2\le N^2 X^{1-\kappa}$ with the other assumptions unchanged. Discard at most $X^{1-\kappa/2}$ additional centers with norm above $N X^{-\kappa/4}$.

**Proof of sufficiency.** If there is an exception, take $0<\delta<\kappa/2$. The isolation input supplies more centers than were discarded on each sufficiently large chosen octave. At one remaining center $B_m=C_N$. The [two-error bound](cyclic-transfer.md) forces price at least $(3/2-o(1))n$. The correlation bound instead forces at least $(3/2-\eta/2)n$. Either contradicts (U). Thus $a=0$. Choosing the never-reaches-one, escape or nontrivial-cycle-basin label gives the full conjecture, boundedness or cycle exclusion respectively. The converse is immediate by taking the zero table. This test is equivalent to its target conditional on the external input. It is a candidate way to use an upper estimate, not a proof of that estimate.

## A more local target and a failed construction

For the correlation version one might try a weighted sum of signals involving only two of the three legs. For a fixed pair of legs, an array independent of the remaining leg has squared cosine at most $1/N$ with $C_N$. Indeed the orthogonal projection is the constant tensor $1/N$. Even the span of all three such spaces has the same projection, because $C_N-1/N$ is orthogonal to each. This rules out a first cheap construction with $\eta<3$. Arbitrary nonconstant factors on the remaining leg are outside this elementary obstruction and must be priced under (U). A one-site impulse should be tested before attempting a more expensive fit.

**Wrong target control.** The same Hart paper (Part V §6) gives many simultaneous comparisons that first meet at 8. Using visits to 5 as a surrogate for reaching 1 can therefore produce an isolated positive label even when all the observed paths reach 1. Any upper argument that applies unchanged to this surrogate is too strong. For example the shortcut starts $4,5,6$ cannot serve as such a test because $6$ visits $5$. The exact replay instead searches for genuine finite instances with the required orientation. Its output certifies only those trajectories.

**Where an upper bound could enter.** The pair-signal test loses the third leg. A construction using all three might take advantage of exact affine coincidences on different dyadic cylinders, sharing network pieces before they are added. Count the sum of the prices after the exponentiation in (U). Giving each possible center or each possible offset its own full label lookup does not save this cost.
