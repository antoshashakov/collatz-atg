# How the arithmetic wire bound works

[Source A, 11 December release](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) · [PDF](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) · [Simultaneous extension](simultaneous.md) · [Index](README.md)

This reconstruction follows the main TeX file. Its manuscript date is 9 December. All numbers refer to the 11 December edition. The arguments below explain the reductions and where they use auxiliary theorems. They do not certify the papers or invoke a comparator.

**The conclusion to use.** An integer array congruent mod $2$ to a product of independent diagonal tensors has at least the target's supremal geometric value. More generally, sufficiently small errors in two different senses still force high value. For Collatz this can drive an upper bound on the number of paths **if** those paths furnish a diagonal and one can independently make the array cheaply. It gives no capacity estimate from a single observed path.

## The direction of the argument

~~~mermaid
flowchart TD
  E["Earlier exact tensor geometry"] --> P["§§3–4 readable labels and Gaussian width"]
  C["§2 determinant and singular values"] --> K["§5 modular preorder and one-dimensional base"]
  P --> K
  K --> D["Assume dimension k is available"]
  D --> L["§6 high precision on labels"]
  L --> N["§7 boundary decoding"]
  N --> W["§8 two errors and a wire barrier in dimension k"]
  D --> U["Suppose dimension k+1 is missing"]
  U --> A["§§9–14 compress and reroute"]
  A --> I["§15 simulate and add identity"]
  I --> X["Contradiction"]
  W --> X
  X --> F["All finite dimensions"]
  F --> T["§§1,8 planar two-error and correlation bounds"]
  T --> B["§16 field traces"]
  J["§17 certificate construction"] --> B
~~~

The proof establishes the $k$-dimensional barrier **before** using it to force dimension $k+1$. The direct argument in dimension one can also use §2. The arrows omit compactness, CAT(0) geometry and coding results supplied by the cited references.

## The quantities and the error budget

[§1, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L151-L338). Put one vector space at each used point, grouping all indices at a common point. Write $D_I(d)$ for the sum of $d$ synchronized basis tensors at the points of $I$ and $Y=\bigotimes_\nu D_{I_\nu}(d_\nu)$. Use bits throughout. Set

$$
\Delta(I)=\sqrt{2\pi}\,\mathbb E\max_{x\in I}g\cdot x,\qquad
w(Y)=\sum_\nu\Delta(I_\nu)\log_2 d_\nu
$$

for standard Gaussian $g$. On the plane this is half the hull perimeter per bit, with a segment priced at its length. Let $\mathcal P_k$ be the supremum over compatible ordinary real or complex spectral systems on the entire $k$-flat, in the chosen field. Every system has the target value $w$. Tensor products add for a *fixed* logarithmic system. Supremizing gives only subadditivity on arbitrary products. For a sum of $r$ tensors on $S$, the uniform upper bound is the largest individual upper bound plus $\Delta(S)\log_2 r$. The proof inserts a block selector and then locally identifies each summand's output spaces. One must pay that selector.

[§8, Theorem 8.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2071). Take an **even** integer $D\ge2$ and integers $B\ge0,Q\ge1$. Decompose $Y=Z+G+L$, with $D^B Z$ integral and $G$ entrywise in $D^Q\mathbb Z$. Define

$$
\epsilon=\frac{\|L\|_F}{\|Y\|_F},\quad \alpha=\log_2(1+3\epsilon),\quad
\beta=\frac B{B+Q},\quad\theta=1-\alpha-\beta,\quad
K_U=\max(0,\mathcal P_k(U)-w).
$$

When $\theta>0$, with $K_0=0$,

$$
\theta(w-\mathcal P_k(Z))\le
\alpha K_L+\beta K_G+\Delta(S)H_2(\theta,\alpha,\beta).
$$

Here $H_2$ denotes Shannon entropy in bits, with three probabilities. Gathering every leg at one center gives $K_U\le\min_o\sum_\nu\log_2 d_\nu\sum_{x\in I_\nu}|x-o|-w$. Dropping the subtracted $w$, taking a point in $S$ and bounding entropy by $\log_2 3$ gives Theorem 1.1 for complex planar tensors. The estimate with $G=0$ holds for arbitrary real or complex entries with $\beta=0$. Corollary 1.2 follows by division by the tensor power $n$ when $B/Q\to0$ and $\epsilon\to0$. Subexponentially many summands cost $o(n)$ at fixed terminals. A bound at a growing set of terminals needs separate bookkeeping.

### Why a cut is weaker

[§2, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L582). Let $r$ be the product of the alphabet sizes meeting both sides of a cut. The flattening of $Y$ is an array of disjoint identity blocks of order $r$, besides zero rows and columns. One block has squared error at most $\epsilon^2r$. The perturbation $I_r-L_0$ has rank $s\ge(1-\epsilon^2)r$, by restricting the error to its kernel. A nonzero minor of order $s$ has magnitude at most $(1+\epsilon\sqrt{r/s})^s$ by the quadratic mean of its singular values. If $R=\operatorname{rank} Z\le s$ on the cut, expand that minor in rows from $Z$ or $G$. More than $R$ rows from $Z$ give zero, so with $D=2$ its magnitude is at least $2^{Q(s-R)-BR}$. For $0\le\epsilon<1$ this gives

$$
R\ge (1-\epsilon^2)r\,
\frac{Q-\log_2(1+\epsilon/\sqrt{1-\epsilon^2})}{Q+B}.
$$

The case $R>s$ needs no minor estimate. Gaussian averaging of log cut ranks prices products of shared labels correctly. It fails at sums because the cut choosing the more expensive summand can change with direction. For wires joining $0$ to $1$ and $1$ to $2$ of dimension $d$ on a line, their full direct sum has integrated log rank $2\log_2(d+1)$, exceeding $\log_2d+2$ for $d>1$. An improved single-cut rank inequality cannot fix this algebraic issue.

### From local maps to Euclidean geometry

[§3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L583-L728) and [§4](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L729-L909). Rescale the logarithm of a restriction-monotone semiring homomorphism. Its binary wire values are a pseudometric by concatenation. Moving one leg of dimension $q$ costs at most the displacement times $\log_2q$. Adjoining trivial factors gives compatible systems. Scalar extension, strict spectral comparison, joint geodesic convexity and complete CAT(0) extension draw on the [earlier Euclidean paper](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/main.tex). A CAT(0) midpoint $m$ satisfies $d(z,m)^2\le(d(z,x)^2+d(z,y)^2)/2-d(x,y)^2/4$. On a flat, convexity and bounded transport make translation a symmetry. Scaling to infinity produces a dominating homogeneous system.

**Corollary 4.1.** A block label is readable at $A$ if each reader's own basis index determines that label everywhere on the support. Copying a label of size $q$ to $B$ costs at most $[\delta(A\cup B)-\delta(A)]\log_2 q$, where $\delta$ is the binary diagonal value. If $T_j$ are the nonzero blocks and $p$ is any law on them,

$$
H(T)\ \ge\ \delta(A)H_2(p)+\sum_jp_j H(T_j).
$$

For rational $p$, project $n$ copies to one word type. Copy its word label to all terminals, then sort every word locally to the same order and keep the word label. Subtract the copy charge from the resulting full diagonal price. Divide by $n$ and use the multinomial estimate, then continuity. The law may be chosen by the analyst. One must first construct *separate blocks*. Duplicating a deterministic trajectory creates no new labels.

**Theorem 4.2.** To extend $\delta=\Delta$ from complete flats to convex regions, place the origin inside the relative hull and contract the configuration by $t$. Zooming at an interior point gives a whole flat in the limit, so the derivative at zero is the Gaussian width. Convexity gives a lower bound. For the upper derivative at $0<t<1$, first share each label with a nearby scaled copy of the hull at no extra cost. For each original vertex the extra copy charge in a direction tends to zero unless it uniquely maximizes that projection. Summation, dominated convergence and integration in $t$ give the reverse bound. Lemma 4.3 uses progression-free extraction of an almost quadratic diagonal from three wires for the triangle upper bound even off a flat.

## How fixed precision reaches the high-precision theorem

[§5, Definition 5.1 and Lemmas 5.2–5.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L912-L1224). Say $X\preceq_M Y$ if for every fixed accuracy rate $c$ and copy allowance $\epsilon>0$ and all sufficiently large $n$, at most $2^{\epsilon n}$ direct copies of $Y^{\otimes n}$ give $X^{\otimes n}$ by dyadic local maps of height $O(n)$ and error in $2^{cn}\mathbb Z+[-2^{-cn},2^{-cn}]$ entrywise. Fix the outer comparison first, then ask for inner accuracy covering denominator and amplification losses. Flattening ranks are monotone by a determinant argument. Strassen's asymptotic spectrum theorem and blocking absorb the subexponential multiplicity, so comparing *all modular points* is sufficient. Rounding maps transfers an even radix to this dyadic test.

To insert a segment point, suppose finitely many old tensor values and the two proposed wire values cannot be extended. Multiply powers of these tests. A doubled or deleted exponent improves the ratio to the proposed value at every actual point, giving a comparison against a direct sum of variants. Eliminate the new point by contracting matched bundles. In the supply one needs only the smaller bundle size, covered by the rounded convex combination. The original point now violates the comparison. Bisection, completion and ultralimits give the line and the positive separation from cube-corner metrics if a higher flat is missing ([Proposition 5.7](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1225-L1296)). Theorem 5.8 is proved only in §15. Corollary 5.9 later uses high-dimensional frame selection to obtain distance-invariant homogeneous Hilbert systems.

[§5, Lemma 5.10 and Corollary 5.11](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1344-L1437). A finite menu dominating a demand at every modular point yields dyadic replacement formulas. Product words choose supplies. Signed binary digit planes turn them into ternary maps and scalar powers. Expand corrections at the *output* to keep the exponential cost of describing a correction independent of its prescribed precision. For products, discard excessive low corrections while keeping $Z+G=Y-L$ together. Only then discard high terms by divisibility. Interchanging those operations would allow a large $G$ to multiply an uncontrolled $L$.

[§6, Theorem 6.1 and Lemma 6.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1438-L1699). For $O(m)$ label bits on fixed terminals, error $2^{-\omega(m)}$ gives the full leading price. With simultaneous error in $D^{\lceil\lambda_m m\rceil}\mathbb Z+[-D^{-\lambda_m m},D^{-\lambda_m m}]$ and $\lambda_m\to\infty$, one pays at most $\Delta(S)\log_2(2+h_m)$ extra, where $D^{h_m}$ clears the small error. The upper estimate used here must hold for **every ordinary terminal spectral point** $f$ after multiplying the proposed cost by $\max_{|P|\ge2}\log_2 f(D_P(2))/\Delta(P)$. Freeze limiting alphabet rates and take one direct-sum alternative per potentially maximizing subset. A strict deficit then yields an impossible modular comparison. To lift an accurate subsequence to all powers, repeat a fixed good block. Expand $T^n=P+Z$ keeping $Z$ integral while removing high terms. For low terms with a large scalar, use $N=Z-A$ again, where $A$ is the approximant. Either divisibility survives or at least a prescribed group of fresh factors is processed. Recording each factor's first processing time explains the logarithmic charge. It is essential. For $J=2^m$ and $L=D^{m^2}$ the matrix $L^{i-j}$ has rank one and agrees with $I_J$ up to these two errors. The denominator exponent $m^2(J-1)$ consumes the leading bits.

[§7, Lemma 7.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1700-L1999). On each direction chamber let incoming indices project the support bijectively onto **all** input words. A nonexpansive-image upper bound $M$ for a high-precision approximation to a signed support tensor must satisfy

$$
M\ge\int\sum_{j\in I_g}\log_2(d_j)\,x_j\cdot g\,d\sigma(g)-o(N)
$$

for $O(N)$ total bits and fixed terminals and chambers. Normalize $\sigma$ by $\int\max_{x\in P}x\cdot g\,d\sigma=\Delta(P)$. Each chamber gets a distant decoding point. Interpolate a replicated tensor between the central preparation and a support diagonal at twice those distances. Copy only the required incoming labels to slightly farther points. These labels decode a full diagonal there. In the outer-radius limit, support-function increments leave exactly the displayed flux. The interpolation uses the signed exterior identity $D_jL_i+L_iD_j=\mathbf1_{i=j}I$ and returns auxiliary diagonal registers. Vandermonde equality tests and sums of squares enforce copying consistently while their combined map stays integral even on inconsistent words. Thus both errors survive. Kirszbraun extension into complete CAT(0) spaces allows an upper bound on an interior construction to be used at the terminals.

[§8 proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2074-L2377). Auxiliary copies of every wire on increasingly fine finite sets penalize distance shrinkage. Compactness turns a flat upper bound into a nonexpansive-image bound with arbitrarily small slack. Add such probes for the three summands and for the selector. Place tiles on an abstract box of side $R$ with one coordinate per terminal and use colocated zero-sum checks on each alphabet. A generic direction orients each check toward the maximizing port. The resulting triangular system has exactly one completion for every incoming word. With $t=R^3$ parallel copies, positions divided by $R$ and $N=tR^{r-1}$, the boundary has $O(N)$ bits and the integrated flux equals $N$ times the enlarged tile price. The interior has $n=RN$ sites counting repetitions.

1. Random independent signed permutations on the ports make the mean input Gram matrix scalar. In one sweep, terms with more than $ln$ low errors have total root mean square norm at most $2^{O(N)}[(1+3\epsilon)2^{-l}]^n$ for $l>\alpha$. Fix one successful realization. Every sweep still decodes the ideal tensor.
2. On the retained terms, more than $un$ high factors give divisibility exponent at least $(uQ-(1-u)B)n$ for $u>\beta$. The discarded small error has clearing exponent at most $Bn$, logarithmic in size after taking its log. This wins the precision required per boundary bit.
3. Fix the correction counts **per center**. The local multinomial selector costs at most $t\Delta(S)H_2(p)$ up to the probe slack. Concavity bounds the combined rate. The number of count vectors costs $O(R^r\log(t+1))=o(N)$ after moving to a fixed fine mesh. The ratio of correction charge to retained fraction increases in each correction fraction. Taking $l,u$ down to $\alpha,\beta$ contradicts the boundary inequality if Theorem 8.1 fails. Singleton labels can be pinned by averaging over their slices.

[Theorem 8.3, Corollaries 8.4–8.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381-L2525). For nonzero Frobenius cosine $\gamma$ to $Y$ one gets $\mathcal P_k(X)\ge w(Y)-\Delta(S)\log_2(\gamma^{-2})$. Balanced signs kill mismatched terms and common permutations average matched ones. Averaging about $\epsilon^{-2}\gamma^{-2b}$ samples on power $b$ gives a small norm error. The selector pays exactly the cosine penalty in the limit. Keeping $r$ out of $q$ entries of a common diagonal achieves equality. In particular, **one retained entry gives zero lower bound**. Tensorizing independently amplified tests, then separating convex sets, gives one probability measure of functionals satisfying all tests on average. It does not identify a single extremal point achieving all suprema. For $E$ opposite-coordinate wires all segments meet the origin, so the gathering excess vanishes. With entry errors $2^{4E}\mathbb Z+[-2^{-4E},2^{-4E}]$ and $\log_2(B+1)=o(E)$ the resulting lower bound is $2E-O_k(1+\log_2(1+B/E))$.

## Why the required flats exist

This long part of A establishes existence of a measuring device. It supplies no complexity lower bound specifically for the Collatz map.

| Section | Operation | Quantitative invariant |
|---|---|---|
| [9](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2528-L2865) | Assuming the next cube is excluded, formulate acceleration on $T$ copies of a bounded-valence signed program. Check memory traces by sorting with deterministic padding. Truncate old scalar exponents before substitution. | Fixed nonrail inputs give a residual of price $\le(2-d_*)E$ on $E$ rails plus errors at precision $1000E$. The replacement uses $eh^\epsilon$ gates for $e$ open pins, $E=\Theta(e)=2^{h+o(h)}$. |
| [10, first half](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2866-L3380) | Turn a squared-distance inequality into a finite supply menu by duality of weighted Euclidean norms. Carry ordered word selectors along connected supply graphs. A six-point replacement admits two placements erasing complementary edges. | For widths $b_e$ and masses $p_e$ use energy $\sum b_e^2/p_e$. The raw $31/16$ factor becomes $31/32$ before rounding when choosing the cheaper placement. Restoring bounded degree requires a fixed Poincaré constant, obtained from cube exclusion and a Grassmannian gap. |
| [10, second half](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L3381-L3856) | Repack over shared affine changes of high coordinates and low-coordinate shears. Bound tails by a second moment, cut exceptional fields, and check the reports locally. | A small total correction width alone cannot bound squared cost. After mixing, $\bar n\sum f^2\le B_r(XF+D^2X^2/R)$. Choose the number of shrinks, moment allowance, group size, then correction cutoff. The load bound halves. |
| [11](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L3857-L4088) | Pack short computation records, force unique memory histories by exact tagged permutation gates, and balance work by cyclic assignment after sorting caps. | Stage cost $(Yh^{-a}+e)h^\kappa\operatorname{polylog} h$ with numerical precision $2048E$. Addresses still have height about $h$. |
| [12](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L4089-L4362) | Long auxiliary segments measure signed components. Form disjoint chains of tiles with large displacement in one direction. Impose short links at their ends. | A positive excess forces a coordinate drop on many chains. Half the weighted Bregman divergence beats the padding charge by a fixed margin. |
| [13](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L4363-L4777) | Inconsistent local metric caps allow a cheaper supply menu by compactness. If consistent but too large, add probes and restore half the demand in small increments, using the divergence estimate. Check routes with delayed shorter calls. | Control $S_0+\max_{0\le x\le a}(\langle z,x\rangle-s f(x))$. Keep low-price terms separately from numerical errors. For the rest, same-layer length including padding is at most $12U$ and enabled child volume at most $100U$. |
| [14](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L4778-L5101) | Splice catalysts in series on original rails. At large displacement $L_0$ the loss from transverse motion is quadratic in $1/L_0$, while the gain is linear. Recurse on address height, then sort directly. | A complete pass sends $Y$ to at most $(Yh^{-a}+e)h^{4\kappa}$. For $4\kappa<a$ a bounded number of passes reaches the acceleration target. Numerical comparisons telescope on the original pins. |
| [15](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5102-L5557) | For every deterministic controller $u$ compare the original $Z(u)$ to its accelerator $\widehat Z(u)$ and then to a further compressed plan $F(u)$. Program the controller to read its own code as data and execute the identity branch or that plan, with each accepting trace counted once. | $Z(u)=I+F(u)$ exactly for this choice. Hence $I=(Z-\widehat Z)+(\widehat Z-F)$ is a tensor of price at most $2E-d_*E/2$ plus errors of precision at least $18E$. Its denominator exponent is $Eh^{O(1)}$. Corollary 8.5 forces price at least $2E-O(\log h)$, a contradiction. |

A proposed dynamical adaptation must justify that the object being shortened can execute the shortened plan plus a known target while preserving signs, selectors and external indices. Arbitrary deterministic recurrences have no such property by definition.

## How the arithmetic comparison works

[§16 definitions and modular obstruction](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5560-L5828). Set an asymptotic parameter $J\to\infty$. In this section “poly” means bounded by a fixed polynomial in $J$. Precision $P$ dominates every polynomial and $\log_2 P\le\mathrm{poly}$. The target $X$ has $\log_2 D_X\le\mathrm{poly}$ including all zero entries and $1\le\Delta(S)\le3$. If $r=[K:\mathbb Q]$, assume $\log_2 r$ and $\log_2|\operatorname{disc}K|^{1/r}$ are polynomially bounded. Use $d_v=[K_v:\mathbb Q_{v_0}]/r$. Size takes the maximum positive logarithmic magnitude over infinite places plus the degree-weighted finite contribution from the *joint* denominator ideal.

**Definition 16.1** requires an integer-coefficient polynomial family with one assigned parameter value producing the desired tensor, a uniform spectral upper bound at **all complex assignments**, polynomial degrees and log coefficient $\ell^1$ norms, and assigned parameters with positive log magnitudes at most $2^{\mathrm{poly}}$. A numerical factorization at one specialization alone cannot justify subsequent radix substitutions.

**Lemma 16.2** supplies the bottleneck. For $g=o(1)$ bounded below by an inverse polynomial, choose $q=\lfloor P^{1/10}\rfloor$ and $t=\lceil J^B\rceil$. One cannot, for every large fixed $B$ with uniform polynomial budgets, decompose $X^{\otimes t}$ into an entrywise $2^q$ multiple, superpolynomially small norm error, and a sum of $m$ scalar multiples of products whose certificate prices sum to at most $t(w-g/2)$ per product, with $\log_2m\le tg/100+\mathrm{poly}+O(\log t)$. Realify by paired conjugates. Round parameters at enormous precision and substitute one Laurent variable for the radix. Dropping exponents below $-\lceil P^{1/20}\rceil$ gives a dyadic grid fine enough for norm error yet with denominator bits $o(q)$. Polynomially bounded log interpolation count recovers this truncation from evaluations. The lower bound $tw-O(1)$ contradicts the upper bound $tw-47tg/100+\mathrm{poly}+O(\log t)$ for a sufficiently large fixed $B$.

[§16, Lemma 16.3 and Theorem 16.4](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5829-L6072). The covering lemma chooses a field element in prescribed local balls of log radii $r_v$ when $\sum d_vr_v\ge\log_2(r|\operatorname{disc} K|^{1/r})$, with finite radii in the value groups and standard integral balls almost everywhere. Chinese remaindering reduces to a coset of a fractional ideal. The trace dual and an arithmetic–geometric mean bound give a long shortest dual vector, so Banaszczyk transference covers the scaled Minkowski space.

Theorem 16.4 excludes a sequence of $T$ with size at most $H$, $P\le H\le2^{\mathrm{poly}}$, provided all of the following hold.

- Every conjugate has a certificate bounded by $w+1$.
- One embedding approximates $X$ with norm error at most $2^{-P^{1/5}}$. Alternatively it approximates an integral $Y\equiv X\bmod 2^q$ of norm at most $2^{H_0}$ to $H_0/g^4$ bits, with $P\le H_0\le H$ and a $w+1$ certificate for $Y$.
- Other archimedean places of total weight $\rho>0$ give $Q$-bit approximations with certificates at most $w-g$, where $Q\le2^{\mathrm{poly}}$ and $\rho Q\ge H/g^4$.

In the alternative case, truncate the correction from $T$ to $Y$ after $\lfloor g^2t\rfloor$ factors. At selected embeddings truncate the approximation errors at the same count. The exceptional factors cost $o(tg)$ and the retained selector description also costs $o(tg)$. Choose the trace multiplier near $1$ at a real special place or $1/2$ at a complex one, tiny at suppressed embeddings and allowed to grow by $2^{g^2tQ/3}$ at the selected places. The covering budget exceeds $-q-5tH+tH/(3g^2)$. The trace is divisible, with the negative of the selected sum serving as the cheap part. Apply Lemma 16.2. Over $\mathbb Q$ there are no other infinite places, so this route cannot use a bare rational orbit table.

[§16, Lemma 16.6 and Theorem 16.7](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6118-L6399). A different argument uses places over one **fixed** prime. Fix a geometrically integral parameter variety over $K_0$, a generic local point and an étale chart $F(a,b)=0$ on $d(a)\ne0$, monic in $b$, with complex polydiscs avoiding the denominators. Here $K\supseteq K_0$, $P\le H\le P\mathrm{poly}$, $\log_2Q\le\mathrm{poly}$ and $Q/P$ must be superpolynomial. Besides size $\le H$ and the special embedding approximation to $X$, require the following.

- Selected places over the chosen place of $K_0$ have total weight at least an inverse polynomial, local log size at most $H$ and approximations at compatible realizations of the generic point to $Q$ bits. The polynomial tensors $F_v$ have degree at most $P$ and joint coefficient size at most $Q\mathrm{poly}$.
- For arbitrarily large fixed $C$ eventually, for every selected $v$ and complex embedding $\sigma$, $\sigma F_v$ admits $QJ^C$-bit approximants with certificate bound $w-g$ on **every sheet** above a subset of base measure at least half. The subset may vary. The families, gap and certificate budgets are uniform in $C$.

The field element chosen as multiplier may now have finite denominators. Clear chart denominators in $F_v^{\otimes t}$, reduce $b$ to a fixed monomial basis and lift only the local scalar multipliers of the resulting coefficient tensors. Subtract those corrections to recover trace divisibility at all places. To control their geometric value, interpolate in the sheets first and then recover coefficients over the positive-measure base. Lemma 16.6 bounds log multiplier growth by $O((D_1+1)\log((D_1+2)/\lambda))$ at degree $D_1$ and relative measure $\lambda$. Choosing $C$ after $B$ pays for all losses. This is considerably stronger input than one congruence of a chosen affine word. [Theorem 16.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6073-L6117) and [Corollaries 16.8 and 16.9](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6400-L6447) replace the geometry by one flattening or the line if one can certify the corresponding bounds.

## What a matrix product needs

[§17, Lemma 17.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6448-L6584) concerns slices

$$
L_{\rm out}\,P_r(y_r)M_r\cdots P_1(y_1)M_1L_{\rm in}.
$$

The target endpoints are both indexed by $(h,\mathbf x)$. A target slice keeps the same endpoint word if $\mathbf y=\mathbf x$, otherwise it is zero. Each output index is copied to a third site, while $h$ is shared just between endpoints. The saving comes from specific access restrictions, well beyond the existence of a matrix-product representation.

- Let memory contain $N$ bits in the sense of log dimension, with $s=J^\varepsilon$ for fixed $\varepsilon>0$. Endpoint bit sizes lie in $[N-s^{-60},N]$. There are at most $s^5$ outputs in two ordered clusters near abscissas $1/3,2/3$ of length $s^{-3}$ with gaps at least $s^{-9}$ on $y=\eta(1-x)$, $\eta^2=s^{-50}/N$. Steps and log dimensions are polynomially bounded. The assigned matrices obey the same positive log norm budget $2^{\mathrm{poly}}$ as the certificates.
- Memory has controllers $C,D$, followers $E,F$ made of $m$ cyclic labels in total, and auxiliary registers including the copied factors and an optional separate slot $k$. Reads preserve the four main labels. In phase A they preserve $k$ and use only $k,E+\mu(k,C),F+\nu(k,C,D)$ with fixed masks. In B they use only $C,E$ and may mix slots. Each **combined** step before projection differs from such a read by relative rank at most $s^{-3000}$ in a common presentation.
- Require $n_{\rm aux}\le N/s^2$, $n_D\ge N/s$, $n_F\le M n_D$ for fixed $M\ge1$, and $(1+m)\log J=o(n_D)$. Controller cardinalities and follower group orders have polynomially bounded prime divisors. Output payloads obey $b_A\ge n_E+n_F-c n_D$ and $b_A+b_B\ge N-c n_D$ for a sufficiently small constant $c=c(M)>0$. In B alone without followers any fixed $0<c<1$ works.

[Routing and degeneration](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6585-L6986) then give certificate bound $w-s^{-52}$. Send half a label directly along the chord and half on a detour. The target excess above the chord per copied bit is $\eta^2(1-x)/(4x)+O(\eta^4)$. Moving a reset slightly earlier saves linearly in its displacement for $D$, while the $F$ detour grows quadratically. Insert low-rank corrections in thin slabs and pay for their sum *there*, before the global contractions. To let a read access the missing digit $v$, propagate $z=u+\ell v$ on its detour. A guess $j$ for the next difference receives weight $t^{j^2}$. Conjugating by the encodings leaves exponent $j^2-2vj+v^2$, selecting exactly $j=v$ in the limit. Explicit control of carries and rank repairs protects the exceptional columns. A second degeneration encodes the controllers. Vary tied read blocks and low-rank factors polynomially, leaving the limiting parameters outside the certificate.

A deterministic map remembering only its current value usually discards input states. Restoring the endpoint identity, paying for output registers and bounding rank of repairs are separate tasks. A parity projection does not grant them.

## The two appendices

[Appendix A, Theorem A.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6991-L7069). For a subgroup $C\le\prod A_j$ of finite abelian groups, or an affine coset, the indicator tensor has a common value in **every** ordinary flat system over **any** field. It equals

$$
\frac{\sqrt{2\pi}}2\mathbb E_g\int_{\mathbb R}
\log_2\frac{|\pi_{S_t}C|\,|\pi_{S_t^c}C|}{|C|}\,dt,\qquad
S_t=\{j:g\cdot x_j>t\}.
$$

Rows of a cut matrix have supports identical or disjoint by the subgroup property. Their nonzero blocks give precisely the rank in this expression. Translation permutes local bases. [Lemmas A.2, A.4 and Proposition A.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7089-L7396) show why integrated rank is exact in this setting. Duplicating at displacement $v$ adds $\|v\|\log_2|C|$. For the lower direction chain many copies, subtract successive words, and triangularize commuting shifts. Taking the leading diagonal and removing character factors yields a long wire and independent differences. Iterating gives a zonotope. Each projected order admits independent digits readable at individual coordinates because feasible next symbols form cosets of equal size. Copy to chamber-specific distant points and back. In the limit the charge at a given point involves only the orders exposing that vertex. Adding the formulas for $g,-g$ yields the cut integral. [The entropy adaptation](entropy-cut.md) replaces exact group decoding in the lower direction.

[Appendix B, Theorem B.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7399-L7536). For $s$ columns spanning rank $r$ use $n$ colors, select a column basis per color and keep the determinant signs. In degree sector $\mathbf k$ let the price be $(\ln 2)H(T_n(\mathbf k))+\sum_i t_i k_i$. If $M_n$ maximizes this over nonzero sectors, then

$$
0\le nF-M_n\le s\Delta_x\ln(n+1),\qquad
F=\mathbb E\max_{\text{column bases }B}\sum_{i\in B}(t_i+x_i\cdot Z).
$$

Here each unit projection of the **same** rotationally invariant $Z$ has logistic tail $1/(1+e^z)$. [Lemmas B.2–B.5 and Proposition B.6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7537-L7953) split colors to get superadditivity and the degree-selector loss. A two-copy shear yields submodularity on spanning lists and exact addition of common segments. In rank one the two-site calculation is $\lim n^{-1}\max_a(\ln\binom na-az)=\ln(1+e^{-z})$. Support by a measure exact on the unit ball then gives exactness on every segment. Differentiation identifies the logistic projections. Adding the zonotope of all pair segments makes minima of scores support functions. Integrating the rank above each threshold and removing the common term gives the greedy maximum over bases. A specific sector only gets an upper bound from the maximum. A lower bound needs an actual nonvanishing sector or additional structure.

The [source bibliography](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7954-L8195) distinguishes prior work on asymptotic spectra, crossing decompositions, group codes and matroids from the arithmetic stabilization and transfer arguments in this paper.
