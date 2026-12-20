# What the simultaneous measurements see on one orbit

[Source S](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex) · [Proof guide](simultaneous.md) · [Guarded arrival sets](orbit-records.md) · [Index](README.md)

These are paper arguments using the stated results of S. All logarithms on this page are natural. The first test identifies an exact failure mode even when one exceptional orbit has been amplified to positive density. It tells us which tensors must change to gain anything from comparing places.

## 1. An exact formula for deterministic records in one sector

Give a finite nonempty alphabet $\Omega$ a single sector $I$ as in [S, Definitions 3.6–3.13](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1916-L2123). Use one variable $x$ with all values in $\Omega$. Consider the context body

$$
\sum_{x\in\Omega}[x]_0 \bigotimes_{i=1}^k [f_i(x)]_{a_i}.
$$

The brackets denote basis vectors, hence all records are deterministic, and the tap at 0 separates assignments. Assume one ordering of the sites works **throughout** the sector. For each $n\in I$ require $n\cdot a_1\ge\dots\ge n\cdot a_k\ge0$. In particular nonnegative heights on the vertical line work. Let $w_i=W_I(\{a_i\})$ be the sector width of that point. For the uniform random variable $X$ on $\Omega$ put $F_i=f_i(X)$.

**Claim.** The cone value under every tensor functional of S is

$$
\boxed{ \sum_{i=1}^k w_i\,h(F_i\mid F_1,\dots,F_{i-1}). }
\tag{1}
$$

In particular every geometric and every local value agree. This is an equality for the subtracted **cone** value. For the ordinary tensor price with no distant copies one cannot simply use (1).

### Proof

First, if both finite variables $A,B$ are available at a source and $B$ is available at a destination no lower than the source in every direction of $I$, then $A$ can be added there for a cost at most the increase of sector width times $h(A\mid B)$ per copy. Take $m$ independent copies. The encoder records the empirical joint type of $(A^m,B^m)$ and the index of $A^m$ among words of that type given $B^m$. The decoder recovers the word exactly. The type costs at most $O(\ln(m+1))$ nats. Given a type $p$, the index has at most $\exp(mh_p(A\mid B))$ values by the conditional multinomial bound. Concavity of conditional entropy and the mean empirical law give total entropy at most

$$
m h(A\mid B)+O(\ln(m+1)).
$$

Append this code at the source for free, copy it by [S, Proposition 3.17](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L2221-L2385), decode and discard auxiliary taps. Additivity on separate products and passage to the limit give the desired upper bound on the increase. The independent copies are actual product contexts, and the code is a function of their variables of the same sector. No conditioning on a deleted assignment is required.

Starting with the floor record only, send $F_1,\ldots,F_k$ in that order. Earlier records can be copied downwards freely to the next destination. At the floor all are functions of $X$. The preceding bound gives the upper side of (1).

For the reverse bound, choose a point $b$ above every $a_i$ throughout $I$ and write $w=W_I(\{b\})$. Starting from the given context, send each $F_i$ from its own site to $b$, again in order. Earlier records are free at the source and already present at $b$. Finally send $X$ from the floor using the full list there as decoder side information. The cost is at most

$$
\sum_i (w-w_i)\,h(F_i\mid F_{<i}) + w\,h(X\mid F_1,\ldots,F_k).
$$

At the end there is a full $X$ at $b$, which alone costs $w\ln|\Omega|$ by the shared-label formula. The original records can be dropped by integral maps. The entropy chain rule gives the lower bound in (1). ∎

### Collatz consequence and the obstruction

Take $\Omega=\{0,\dots,2^j-1\}$ and the single record $f=\mathbf1_{E_j(m)}$ at positive vertical height, with [the future guard in (1) of the record construction](orbit-records.md). Its cone value is exactly the sector width times the binary entropy of $|E_j(m)|/2^j$. The proportion is at most $1/2$ because only odd starts qualify. Under the prescribed-target theorem, a least failure forces a positive lower bound for this cost at all large $j$ for that fixed $m$. Conversely an upper bound tending to zero along an unbounded sequence for every fixed $m$ would exclude both escape and cycles.

But the local losses are **identically zero** by (1), even when every indicator in a list of arrival and survival tests is added at ordered heights. The inequality in [S, Proposition 3.21](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L2475-L2515) only compares these zero losses to a nonnegative budget. It cannot supply the requisite upper bound. Changing the prime, the scale, the deterministic observables or the order of vertical heights never fixes this. Possible departures from the proof include sites whose order changes within the sector, distinct sectors for separate variables or genuinely coefficient-dependent readings.

A useful check is to put a binary indicator equal to one on exactly one of $N$ starts. The cost equals the width times $\ln N-(1-1/N)\ln(N-1)$, which tends to zero. It has no fixed lower gap before amplification. If the function is constant, the cost is exactly zero.
