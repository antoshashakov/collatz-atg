# Detecting a single counterexample with two-error rank

**Outcome · new paper deduction from existing Lean results.** Every single counterexample to Collatz would force certain binary matrices to resist *both* a small real error and an unbounded divisible error at once. The test is sharp for matrices when the precision is uniform. It supplies the lower bound under failure. Producing the required approximation of the actual basin is open.

[Precision theorem and construction](mixed-rank.md) · [Exact checks](checks/mixed_rank.py) · [Handoff](handoffs/affine-detector.json)

## 1. Why these rows see one bad integer

Use the shortcut $T(2n)=n$, $T(2n+1)=3n+2$. Write $f(x)=1$ if the positive orbit reaches 1, and $f(x)=0$ otherwise. The shortcut contracts an odd step followed by an even step in the official map. It preserves reachability of 1. The official reduction separates boundedness of every orbit from triviality of all positive cycles.

Fix a depth $a\ge0$ and $N\ge2$ offsets $s_i\ge0$. Write $O_a(s)$ for the number of odd departures in the first $a$ shortcuts. For every $n$,

$$
 T^a(2^a n+s_i)=3^{O_a(s_i)}n+T^a(s_i).
$$

This follows by induction, as the added term is divisible by two before each of the $a$ steps. **Require the $N$ pairs $(3^{O_a(s_i)},T^a(s_i))$ to be distinct.** The pair $8n+4,8n+5$ would fail this test. Even $a=0$ and $s_i=i$ work.

The target $A_k$ consists of the $2^k$ rows indexed by $2^k\le n<2^{k+1}$ with entries $f(2^a n+s_i)$. A single escape or nontrivial cycle makes $f$ nonconstant. The following arithmetic results convert this one exception into many detectable rows.

* [Hart’s criterion in the campaign ledger, lines 55–120](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterion.lean&raw=1) forces one prescribed affine disagreement to occur above a pair-dependent inverse logarithmic threshold on infinitely many dyadic octaves under failure. Lines 61–69 alone do not synchronize the two orientations.
* [Adaptive rank, `robust_columns` and `open_steps_of_adaptive_rank`, lines 992–1017](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineRankAdaptive.lean&raw=1) gives the stronger statement needed for $N$ columns. Under failure some $B\ge0$ works on infinitely many *common* octaves. For every field and every nonzero coefficient vector $u$, even allowing a constant $c$, more than $2^k/k^B$ rows satisfy $c+A_k(n)u\ne0$. Apply the result with predictor $f$ itself. See the [mathematical argument](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e53df55b1).

The ledger files inspected had server identifiers `4c91bf772d42` and `ba4aded18f67` respectively, with zero reported placeholders. These are source checks. The new rank transfer below has not been checked in Lean.

## 2. The exact sufficient theorem

**Open approximation problem.** Find one fixed admissible $(a,s_1,\ldots,s_N)$ and, on every sufficiently late octave, rational matrices $Z_k,G_k$ with precision integers $q_k\ge1,b_k\ge0$ and rank budgets $1\le r_k<N$ such that

$$
\begin{aligned}
 2^{b_k} Z_k &\text{ is integral}, &
 G_k&\in 2^{q_k}\mathbb Z^{2^k\times N},\\
 \operatorname{rank} Z_k&\le r_k, &
 (N-r_k)q_k&>r_k b_k,\\
 \|A_k-Z_k-G_k\|_F^2&=O_B(2^k/k^B)
 &&\text{for every fixed } B>0.
\end{aligned}
$$

A variant may allow a different construction for each required $B$, provided the same column set works and the estimate holds for every sufficiently large $k$ for that $B$.

**Implication.** Delete each row with an entry error above $\delta_N=1/(4N\cdot N!)$. The number deleted is at most $\delta_N^{-2}\|A_k-Z_k-G_k\|_F^2$. On the remaining rows [Theorem 1](mixed-rank.md#1-a-sharp-finite-threshold) gives a nonzero null vector modulo 2. On the full matrix its nonzero residuals occur only on deleted rows. Increase the requested decay exponent by one to absorb all constants. The adaptive rank theorem now gives `NoNontrivialCycle ∧ NoDivergentOrbit`, hence the official conclusion by the reduction. Conversely, if all positive starts reach 1, take $Z_k=A_k$, the all-ones matrix of rank one, and $G_k=0$. Thus the open approximation problem is equivalent to Collatz.

More usefully, on the octaves supplied by the ledger under failure, **all** approximations satisfying the rank and precision constraints obey

$$
 \|A_k-Z_k-G_k\|_F^2>\delta_N^2\,2^k/k^B .
$$

This conclusion is uniform over arbitrarily large entries in $G_k$ and allows the rank, precision, mode of approximation and real errors to change with the octave. For a second binary predictor $g$ one can first charge the $g\ne f$ entries separately. For pointwise accuracy on all but $O_B(2^k/k^B)$ rows, no norm bound on the discarded rows is necessary.

**Why the precision inequality matters.** If $(N-r)q\le rb$, [the cyclic construction](mixed-rank.md#upper-bound) gives a rank-$r$ decomposition for **every** Boolean table, with maximum error $O(2^{-\lfloor b/(N-r)\rfloor})$. Take $b$ proportional to $k$ if desired. This also works for tables encoding disjoint basins in a map with known cycles. It uses $A$ as input, so its success says nothing about predicting the orbit. Asking only for rank deficiency and high divisibility would miss the issue.

## 3. An elementary two-column version

Set $A(n)=(f(n),f(n+h))$ for fixed $h\ge1$, let $r=1$ and require $q>b$. By the determinant argument two good rows cannot display both $(1,0)$ and $(0,1)$. The two orientation counts on an octave differ by at most $h$ because their signed difference is $\sum_n(f(n)-f(n+h))$. Thus both counts are at most the number of bad rows plus $h$. This proves the implication using just Hart’s single-pair criterion. The argument works for every step size $h$ fixed before taking $k\to\infty$.

For these particular rows, if the entry error is bounded by $\delta$ it suffices that $2\delta+2\delta^2<1$. Indeed the determinant of a perturbed identity differs from 1 by at most this amount. This estimate does not require any simultaneously realized patterns other than the two orientations. The matrix approximation target still requires a genuine upper bound.

## 4. What a new mechanism must supply

An admissible search can start from a sum of first-entry indicators and a low-rank dyadic approximation of their joint shifted table. If $H_t(x)$ marks first entry at 1 at time $t$, then $f(x)=\sum_{t\ge0}H_t(x)$ with at most one nonzero summand per $x$. Any truncation must account for late successful entries. A low-rank approximation of a fixed-time slice leaves the ranks of the sum uncontrolled. The small real error and the divisible error must belong to the same decomposition. A construction costing one dyadic denominator bit for every precision bit is already useless for the two-column version.

The first decisive test is to force two opposite unit rows at one cut. With $N=2$ and $q>b$ they certify a failure of the proposed approximation on at least one row, regardless of the real magnitudes of the auxiliary integers. With $q=b$ the rank-one matrix

$$
 \begin{pmatrix}1&2^{-b}\\ 2^b&1\end{pmatrix}
$$

approximates $I_2$ to those very errors. This is the [rank-one example in ATG](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1504-L1512). The higher-rank construction shows that taking more columns does not remove the precision issue.

A finite test on the true reaches-one bit is inherently asymmetric. A proof of arrival certifies a 1. A failure to arrive before a deadline gives no certified 0. For this reason the [exact checks](evidence/mixed_rank.json) use every possible binary pattern on the two displayed dimensions. They test the algebra independent of the unknown dynamics.
