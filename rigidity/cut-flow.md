# Unequal clocks and a finite comparison of two cuts

**Constructive upper, one unresolved estimate.** For the actual width-16 copy the error can be bounded using a weighted graph on a smaller octave instead of the $XN$ comparisons. Comparing with the same graph one octave lower makes **any uniform factor below 1** sufficient for an actual power saving. All paths that fail the reduction to this graph have **polynomially small** mass, including the cap loss when $L\ge X^{1+\tau}$. The required contraction remains open. The number of remaining graph edges counted with multiplicity has only a logarithmic saving by the known merger estimate.

[Why a smaller saving suffices](copy-threshold.md) · [Arithmetic replay](checks/cut_flow.py) · [Data](evidence/cut_flow.json) · [Structured report](handoffs/cut-flow.json)

## 1. Precise finite construction

Use the notation and the three labels of [the width-16 test](copy-threshold.md). Fix a dyadic $Y=2^s\le X/2$ with $s\ge11$. From each integer in $[X,2X+N-2]$ follow $T$ for at most $J$ shortcuts, stopping sooner on its first visit to $[1,2Y)$ or first exit from the cap $L$. A first visit below $2Y$ lands in
$$
 I_s=[Y,2Y)
$$
since $Tz\ge z/2$. Map the start to that integer. An exit is a known 1 for $c_L$, so map it to the vertex $Y$ which has value 1 by halving. For $b_L$ put an exit aside, or keep it as a separate known vertex of value 0. For the true bit ignore the cap. Put a timeout aside. Let $U$ be the count of starts put aside, including the exits if so treated. A stage starting at $X=2Y$ has target strictly below $X$. The formulas below with $U$ assume exits for $b_L$ are put aside.

For each internal edge of the positive shortcut graph known to preserve the label, identify its endpoints. This can use any chosen paths inside the cap, including paths longer than $J$ and visits below $Y$. The quotient on $I_s$ or the slightly larger interval in §3 may identify every vertex known to have the same bit, even by different certificates. Examples include paths from independent low targets to 1, all certified exits for $c_L$, or two distinct paths ending at one actual vertex. Checking these paths never requires conditioning a parity distribution on a chosen clock. Denote the resulting vertex map by $\pi$.

Build two undirected weighted graphs on the quotient vertices.

* $G$ has an edge of weight $1/(XN)$ between the two projected endpoints of **every retained copied-column comparison**, counted with multiplicity. Drop loops. If either start is put aside, omit the comparison.
* $P$ has an edge of weight $1/Y$ between $\pi(y)$ and $\pi(y+1)$ for $Y\le y<2Y-1$, again dropping loops. It is connected because it is a quotient of a path.

Write $G(S)$ and $P(S)$ for the total crossing weight of a vertex subset $S$. For a one-vertex graph set $\Lambda=0$. Otherwise put
$$
 \Lambda=\max_{\varnothing\ne S\subsetneq V}G(S)/P(S). \tag{1}
$$
In particular this is a label-free ratio once the permitted identifications have been established. Taking the maximum over the colorings compatible with further certificates is also valid. With $D_Y$ the number of adjacent bit changes on $I_s$,

$$
 \boxed{\quad \frac{\eta^2}{XN}
 \le \frac{2U}{X}+\Lambda\frac{D_Y}{Y}.\quad} \tag{2}
$$

Indeed the actual ones give a single cut, common to both graphs. Across retained comparisons its weight is the exact normalized squared error. Each omitted start occurs at most $N$ times as a column entry and at most $N$ times as a representative. The lower bound on the rank of the original high matrix has no implication for the rank of either graph. In particular the small graph alone gives no low-rank factorization of $H$. It bounds the residual of an already specified rank-$N/16$ matrix.

## 2. Polynomial cost of stopping short

Let $\gamma=1-H_2(\log_3 2)=0.050044\ldots$, where $H_2$ is binary entropy. Fix $0<\rho<1$ and $0<\epsilon<\gamma$. Take $s=\lfloor\rho k\rfloor$. With $J=C_\epsilon k$ rounded up, one has the elementary bound
$$
 \frac{U}{X}\ll_{\rho,\epsilon} k^2\big(Y^{-\gamma+\epsilon}+X/L\big). \tag{3}
$$
The cap term is unnecessary for $c_L$ or the true bit. This is the polynomial-cutoff version of the first-failed-stage counting method in [the uniform entrance note, §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72). No analytic first-entrance theorem is needed here.

Choose $1/2<p<\log_3 2$ so that $1-H_2(p)>\gamma-\epsilon$. Choose $\alpha$ with $p\log_2 3<\alpha<1$. Starting at $R=X$, use descending dyadics $R'=\max(2Y,2^{\lfloor\alpha\log_2R\rfloor})$ until $2Y$ is reached. At the first stage the starting point is the original integer in $[X,2X+N-2]$. At later stages use the first entrance below $R$, with value $z\in[R/2,R)$. Require a visit below $R'$ in at most $r=\log_2R$ steps. An earlier exit for $c_L$ is already successful. For $b_L$ discard an exit before the visit. The total clock is at most $k/(1-\alpha)$ by a geometric series.

For the first stage count exceptions among $[1,3R]$ and for later stages among $[1,R]$. Each is a union of full parity periods of length $2^r=R$. For at most $pr$ odd steps through date $r$,
$$
 T^r z\le3R^{p\log_2 3}+R^{\log_2 3-1}< R'
$$
for all sufficiently large scales. The upper binomial tail is at most $2^{-r(1-H_2(p))}$. The prefix slope $3^{s_i}/2^i$ with $s_i$ the odd count is a nonnegative mean-one martingale. Thus the additional fraction charged for early exits is at most $3R/(L-(3/2)^r)$ when required. At this stage the number of exceptional $z$ is therefore
$$
 O_\epsilon(R^{1-\gamma+\epsilon}+R^2/L).
$$

The distribution of an arriving $z$ need not be uniform. For a fixed later stage ending its approach at $z$ at time $t\le J$, write $v_i=T^i x$ for the original start $x$ and $j$ for the number of odd steps to arrival. All $v_i$ before arrival are at least $R$. Consequently

$$
 x\le 2^t z/3^j
 =x\prod_{i<t,\ v_i\ {\rm odd}}\left(1+\frac{1}{3v_i}\right)
 \le x\exp(J/(3R)).
$$

Since $R\ge 2Y\gg k$ and $X\le x<3X$, only a bounded number of exponents $j$ occur for fixed $t,z$. For each such exponent there are $O(1+J X/R)$ possible integers $x$ in this interval. Summing over $t$ gives $O_\epsilon(k^2 X/R)$ starts per exceptional $z$. This reasoning uses the entire prefix from $x$ at once. It avoids a product of stage distortions. Summing over the distinct dyadics gives (3).

For example $Y=2^{\lfloor k/2\rfloor},\,L=X^2$ makes the omitted fraction $O(X^{-0.024})$ after choosing $\epsilon$ small enough and absorbing logarithms. Its contribution to the **norm** is $O(NX^{-0.012})$. This saving is real but covers only the comparisons put aside.

## 3. A constant contraction suffices with no pair law

Use $Y=X/2$ and $J=k$. If no visit below $X$ has occurred by time $k$, then $T^k x\ge X$. The **first stage** of §2, with $p$ as there and no subsequent stages, gives
$$
 \frac UX=O_\epsilon(X^{-\gamma+\epsilon}+X/L). \tag{4}
$$
This estimate charges all early cap exits if necessary. The cap term disappears for the true bit.

Replace the comparison graph $P$ in §1 with the **same copied-column construction one octave lower**. Specifically put $N_Y=Y/32$, extend the vertex quotient to $[Y,2Y+N_Y-2]$ and give each lower copied comparison weight $1/(Y N_Y)$. Denote this graph by $Q$. Its cut on the true ones is exactly
$$
 E_Y=\|H_Y-Z_Y\|_F^2/(Y N_Y).
$$
The lower graph contains every adjacent edge on $[Y,2Y]$ via the first block and is connected on the extension by the overlapping width-16 blocks. More explicitly, for each block its representative runs through a length-$Y$ interval, and its first displaced column links every consecutive pair there. Every later column links back to a representative.

**Sufficient theorem.** Take the uncapped harmonic bit for reaching 1, or for either of the events "bounded" and "does not eventually enter a nontrivial cycle". Given constants $c<1$ and $\delta>0$, suppose for every sufficiently large dyadic $X$ the following cut comparison holds for the finite graphs built using any certified equalities valid for the bit,
$$
 G(S)\le c Q(S)+O(X^{-\delta})\qquad\text{for every cut }S. \tag{5}
$$
The implicit constant is uniform. It suffices to exhibit a routing with congestion at most $c$ after discarding $O(X^{-\delta})$ demand. The construction can use only finite internal paths, charging crossings of a search cap $L\ge X^{1+\tau}$ to (4) with any fixed $\tau>0$. In that case identify no distinct endpoints merely because they exceeded the search cap. Alternatively prove (5) for the actual finite bits uniformly along arbitrarily large caps for each sufficiently large $X$, with uniform constants in the two scales. For each fixed $X$ the two finite matrices then stabilize entrywise to the two indicated harmonic bits, so the inequalities on the true cuts pass to the limit.

Write $E_X=\eta^2/(XN)$. The comparison and (4) yield, for every fixed $\sigma<\min(\delta,\gamma,\tau)$,
$$
 E_X\le c E_{X/2}+O(X^{-\sigma}).
$$
Take $0<c<1$ by increasing $c$ if necessary. For any $\beta<\min(\sigma,-\log_2c)$ with $\beta>0$, multiplying by $X^\beta$ and summing a geometric series gives
$$
 E_X=O(X^{-\beta}),\qquad
 \eta=O(N X^{-\beta/2}). \tag{6}
$$
For instance $c=0.99$ with discarded mass $O(X^{-0.02})$ and $L=X^2$ would give $\beta=0.014$. This requires a fixed improvement at each scale. The requested generic determinant threshold is much smaller than (6), but (6) already suffices for these copied columns.

**Implication without W.** By [the deterministic estimates (2) and (3)](copy-threshold.md#2-two-deterministic-estimates), $D_X/X\le64 E_X$ where $D_X$ counts adjacent changes in the octave. In particular $\sum_k 2^{-k}D_{2^k}<\infty$. For $g_k(u)=f(\lfloor2^k u\rfloor)$, $1\le u<2$, the $L^1(du)$ difference of consecutive profiles is at most $2^{-k-1}D_{2^{k+1}}$ since the even subcells agree by halving. Their limit exists in $L^1$ and is binary almost everywhere. Estimate (3) there makes the limit invariant under the normalized multiplication-by-3 rotation. Its angle $\log_2 3$ is irrational by unique factorization. Every nonzero Fourier coefficient of the limit in the logarithmic coordinate therefore vanishes, so the limit is constant.

Under failure, an odd target prime to 3 in the bad class and the target 1 in the good class each have positive lower predecessor density by [the public Lean theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L6-L9). Each such target can be reached by taking an odd step and removing powers of 2 in its component. Each color then occupies a fixed positive proportion of every sufficiently large octave. Indeed, if at least $aX$ inputs through $X$ have that color, discard inputs below $aX/2$ and double the rest into $[X,2X)$. At most $2+\lceil\log_2(2/a)\rceil$ inputs coalesce at a single output. This contradicts a constant limit. The boundedness and cycle conclusions therefore follow separately, or both for the reaches-one bit. The same implications to the official ordinary map and the exact [Lean targets](../lean/ATG/Targets.lean) as in [the width-16 test](copy-threshold.md#1-construction-error-and-direct-target) apply. The cut comparison is the open step, and no W law, cap clock law or merger asymptotic is used in this implication.

A fixed block of several octaves also works by using $Y=2^{-b}X$ for fixed $b>0$ and comparing directly with $Q$ there. For large $X$, the same prefix tail proves (4) with $X$ replaced by $2Y$ in the test of the terminal height. Use $-\log_2(c)/b$ in the range for $\beta$. This permits occasional bad individual scales.

## 4. A polynomially smaller graph and sparse corrections

At scale $Y$, [the balanced merger estimate of the original construction](../research/anchors.md#what-is-known-about-pairs) gives $D_Y/Y=O(s^{-1/2}+Y/L)$, with zero cap term for the true bit. The same argument over the high comparisons gives $\sum_e w_G(e)=O(k^{-1/2}+X/L)$ for fixed $\rho$, where the notation means total edge weight before taking a cut. Indeed within $k-s-1$ steps all inputs are still at least $2Y$. A balanced merger in that time forces the two retained images to agree unless an exit intervenes. If the common trajectory is later put aside, the edge was omitted. Use the prefix martingale on each marginal to bound early exits. These bounds need no probabilistic assumption on an edge after conditioning on its survival.

Here are quantitative targets for the same integral copied matrix $Z$ with rank at most $N/16$, denominator exponent zero and $G_{\rm divisible}=0$ at any $q$.

| Additional input at $Y\asymp X^{1/2},L=X^2$ | Norm bound from (2) | What follows |
|---|---|---|
| None beyond balanced mergers | $O(N/k^{1/4})$ by the direct construction | Existing estimate |
| $\Lambda=o(1)$ on an unbounded dyadic sequence | $o(N/k^{1/4})$ | Corresponding official step under [the sharper test's inputs](copy-threshold.md#3-explicit-external-inputs-and-prior-work) |
| $\Lambda\le X^{-\zeta}$ on such a sequence for fixed $\zeta>0$ | $O(N X^{-\min(0.012,\zeta/2)})$ | Polynomial saving and the same conditional implication |
| $2U/X+\Lambda D_Y/Y\le N^{2/3}/(4XN)$ | $\eta\le N^{1/3}/2$ | Generic [determinant test](hankel-precision.md) without the pair law |

The last line typically requires taking $U=0$ by resolving the exceptional starts or carrying their own comparison graph. Equation (3) alone is far too weak for it. For the cycle bit the first three rows can use $L=3X$ for (2) and (3), but early exits can prevent the additional estimate on the **total** edge weight of $G$ at this cap. That estimate is unnecessary if one proves the stated bound on $\Lambda$ directly.

**A path certificate.** For each edge of $G$ choose one or more paths of $P$ joining its endpoints, splitting its weight among them. If each edge of $P$ carries at most $c$ times its weight then $\Lambda\le c$, since every demand crossing a cut uses some crossing edge. A second check is positive semidefiniteness of $c\,\mathrm{Lap}(P)-\mathrm{Lap}(G)$ by rational elimination. Testing on indicator vectors verifies (1). A simple negative test is a singleton cut, or the cut given by one identified terminal.

**A smaller test using sparse corrections.** One may omit a set of demand edges of total weight $e$ before these checks and add $e$ to (2). The aim is $e=o(k^{-1/2})$ and $c=o(1)$ on a sequence. Thus a small number of failures need not dictate a worst cut. For instance a subset of $O(Y^{1-\delta})$ first-entrance integers for fixed $\delta>0$ can be erased for cost $O(k^2Y^{-\delta})$ by the last counting argument of §2 applied to the final entrance below $2Y$. This counts the **actual integers in the interval**. Erasing that many components can cost much more, since one component can contain a positive fraction of the interval.

**Implementation.** The initial stages cost $O(Xk)$ arithmetic operations. Column multiplicities for a fixed displacement $a\in[0,15]$ are the number of integers $u\in[0,N/16)$ with $X\le m-16u<2X$, where $m$ is the representative start. They are computed in constant time, so the demand graph takes $O(16X)$ operations and $O(\min(X,Y^2))$ nonzero entries. A chosen internal equivalence graph adds the cost of tracing its paths and a disjoint-set data structure. The graph on all of $[1,L]$ is allowed but can defeat the economy of the construction. A spectral certificate on $v$ quotient vertices costs $O(v^3)$ rational operations by elimination. Exhaustive cut enumeration is used only on tiny graphs in the replay.

Both the graph folding by $T$ and the low certificates depend on the positive shift. A test ignoring every fixed small target is inadequate. For example, omitting the edge from 5 makes the planted label avoiding 5 a legitimate common cut. Its positive-density classes obstruct a vanishing ratio by [the width-16 test](copy-threshold.md), provided the two octave estimates hold for this label. The replay also checks $3x-1$ and $3x+5$. No transfer of positive-shift theorems to these controls is assumed.

## 5. Exact stress test

Run `python rigidity/checks/cut_flow.py --check` from the repository root. The lower scale is $Y=X/2$. The tiny test enumerates all cuts without complements and reports $\max_S G(S)/Q(S)$ and $100XN\max_S(G(S)-0.99Q(S))_+$. Thus the positive part is the **smallest** additive error in (5) at factor $0.99$. It can be less than the cost of discarding a common set of edges. At $X=8192$, $XN=2{,}097{,}152$, the results are

| Quotient | Vertices | Ratio at $J=13$ | Ratio at $J=256$ | Excess times $100XN$ at $J=256$ |
|---|---:|---:|---:|---:|
| $+1$ complete components | 1 | 0 | 0 | 0 |
| $+1$ 35-step lower prefixes | 11 | $163/60$ | 4 | 697920 |
| $+1$ omit edge from 3 | 2 | $9/20$ | $1/2$ | 0 |
| $+1$ omit edge from 5 | 2 | $51259/62520$ | $46099/46890$ | 0 |
| $-1$ complete components | 3 | $608651/750728$ | $17171/17062$ | 1230328 |
| $+5$ complete components | 6 | $43791/52427$ | $104857/104854$ | 630924 |
| $+5$ divisibility by 5 | 2 | $43791/52427$ | $104857/104854$ | 630924 |

For the positive shift the short clock omits 726 starts and the longer clock omits none. Both are finite tests. The complete quotient groups by the actual terminal cycle or the planted root, with all paths replayed. The prefix version uses only internal edges within 35 steps of each start in the lower window. That horizon is the first with at most 11 quotient vertices, for a small cut enumeration. The $+5$ divisibility quotient is valid because $5\mid x$ if and only if $5\mid T_{+5}x$.

The nontrivial $+1$ test refutes automatic contraction from short real overlaps. The signed and shifted controls illustrate how dropping even a modest number of paths can conceal a failing cut. Conversely the planted 5 control passes factor $0.99$ on both of the tested scales at the long clock, even though an asymptotic power saving is impossible by §3 with its fixed defect allowed above the base interval. The planted 3 control has zero-density exceptions and truly can contract. The proof needs control of the additive excess over a growing sequence of scales, not an isolated ratio. A next constructive test is to join first the components of an offending cut whose prescribed lower-prefix clocks ended at different dates, paying separately for sparse endpoints by §4.
