# A signed comparison across neighboring caps

[Linear-cap error](cap-profile.md) · [Exact sweep](cap_growth.py) · [Data](cap-growth.json) · [Handoff](handoffs/cap-growth.json)

**Paper deduction.** There is a finite graph test for the two upper bounds using only squared component sizes. It compares the signed change over a whole octave with the changes at those caps divisible by six. At these selected caps the only operation is adding a single new leaf to an existing component. A comparison with factor 6 would suffice. The factor produced by the general calculation is $6.2132453297675\ldots$. We derive both the target and the obstruction. The strict improvement is open.

## 1. The graph and the target

Use the shortcut $T(2x)=x,\ T(2x+1)=3x+2$. At cap $l$ draw its edges on the vertices $1,\ldots,l$, keeping an edge only when its head is in this interval. Ignore directions for connectedness. Each component is either an exit tree with a unique outgoing edge deleted, or a component with a directed cycle. Let

$$
 S_D(l)=\sum_{\text{exit trees }A}|A|^2,\qquad
 S_C(l)=\sum_{\substack{\text{components }A\\
 \text{with a cycle disjoint from }1}}|A|^2.
$$

Use one choice of $S$ throughout each test. Put $\Delta_y=S(y)-S(y-1)$ and for $X=2^k$ define

$$
 I_X=S(2X)-S(X),\qquad
 U_X=\sum_{\substack{X<y\le2X\\6\mid y}}\Delta_y,\qquad
 W_X=\sum_{\substack{X<y\le2X\\2\mid y,\ 3\nmid(2y-1)}}\Delta_y .
$$

At every cap sampled by $W_X$, no old vertex points to the new one. Its only possible predecessor inside the old box would be $(2y-1)/3$. The new vertex $y$ points to $u=y/2$. Hence $\Delta_y$ is $2b+1$ if the previous component of $u$ is of the selected type and has size $b$, and zero otherwise. At caps sampled by $U_X$, even $u$ has no predecessor in the old box, since it is a multiple of three and the even predecessor $y$ is still outside. All other cap increments are kept with their signs in $I_X$. For instance a whole exit tree can be absorbed into a cycle basin.

**A sufficient structural estimate.** Prove along an unbounded sequence either

$$
 I_X\le 6U_X+o(X^2)
 \quad\text{or}\quad I_X\le3W_X+o(X^2). \tag{1}
$$

The first asks for the mean signed increment over all caps to be at most the mean over multiples of six up to $o(X)$, and the second compares to the two indicated even classes. For $S_D$ this would give **noDivergentOrbit** and for $S_C$ it would give **noNontrivialCycle**. There is no classifier for an infinite orbit in (1). Both sides are finite integer counts, evaluated by one sweep using $O(X)$ space and $O(X\log X)$ time even with union by size alone.

## 2. What is proved

Retain the slope process $R_j$ and $Q(z)=\Pr(\sup_j R_j\le z)$ of [the cap profile](cap-profile.md). Put

$$
 p=\int_0^1Q(1/t)\,dt,\qquad q=Q(2).
$$

Both are positive by the martingale bound. A true component means an equivalence class of integers whose trajectories meet, allowing different clocks. Write $d_i$ for the natural density of component $i$. For the $D$ test sum over components with unbounded orbits and for $C$ over components with nontrivial cycles. Define $V=\sum_i d_i^2$. Below we prove

$$
 \boxed{\quad
 \frac{S(l)}{l^2}\to p^2 V,\quad
 \frac{I_X}{X^2}\to3p^2 V,\quad
 \frac{U_X}{X^2}\to \tfrac12pq V,\quad
 \frac{W_X}{X^2}\to pq V .
 \quad} \tag{2}
$$

In particular the two signed differences have the same limit after normalization,

$$
 \frac{I_X-6U_X}{X^2},\quad
 \frac{I_X-3W_X}{X^2}
       \quad\longrightarrow\quad 3p(p-q)V. \tag{3}
$$

The sign is strict for $V>0$ because $p>q$. A certificate using 22 steps will prove that inequality. The analytic input is [Tao's positive estimate with a clock](tao-clock.md), via [the repeated comparison](linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test). The implication from one failed seed to positive density uses [Mazur's fixed-target theorem as formalized in Lean](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L7-L11).

### Converting a signed upper estimate to the actual matrix

Let $\sigma$ be either limit in (3), and $d=\sum_i d_i$ the density of the selected event. For every sufficiently large integer $Y$ and every fixed $B>0$,

$$
 d\le\sqrt{\frac{Y\sigma}{3p(p-q)}}+O_B((\log Y)^{-B}). \tag{4}
$$

Indeed the union of all true components missing $[1,Y]$ is invariant and has limiting density $O_B((\log Y)^{-B})$. Apply (7) of the repeated comparison without a cap at lower scale $\log_2 Y-1$ and exponent $B+1$, where the lower interval is clear. At most $Y$ components remain. This proves countable additivity in this instance and gives (4) by Cauchy–Schwarz.

For the overlapping matrix with $N=X/32$ and fixed cap $L=\lfloor\lambda X\rfloor$, $\lambda>1$, use rank one, $b=0$, $G=0$ at arbitrary precision and candidate $\mathbf J$. Write $B_Y$ for the upper bound in (4). Then [the exact cap profile](cap-profile.md#1-the-explicit-formula) gives the respective limiting upper bounds

$$
 \lim_{k\to\infty}\frac{\|H_X(c_L)-\mathbf J\|_F^2}{XN}
 \le q_\lambda B_Y,\qquad
 \lim_{k\to\infty}\frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}
 \le 1-q_\lambda+q_\lambda B_Y .
$$

Use $\sigma$ from the matching graph in each case. Under (1), $\sigma=0$, so taking $Y\to\infty$ achieves the required upper bound. A bad component contains a target prime to three, obtained after an odd departure. Mazur's theorem then gives a positive component density, contradicting (4). This includes one exceptional integer. For a stay error tending to zero use $L/X\to\infty$ after the density conclusion.

## 3. A large finite component inside a true component

Here are the details proving (2). In a fixed true component $i$ choose a representative $z$. For $l\ge z$ let $A_i(l)$ be the component of $z$ in the finite graph. For large $l$ this is an exit tree when the true orbit escapes, and contains the cycle when the orbit is bounded. The sets $A_i(l)$ increase with $l$ and exhaust the true component. Indeed any two forward trajectories that meet have a finite connecting path.

For each cap the label

$$
 h_l(x)=\mathbf1\{x\in i,\ x\notin A_i(l)\}
$$

is invariant on internal edges. On every fixed finite initial interval it is eventually zero. Thus the [late-crossing argument](cap-profile.md#3-late-cap-crossings-on-bounded-trajectories) applies to this label too. Precisely, for each fixed $0<\alpha<\beta$ the fraction of $x\in[\alpha l,\beta l)$ with $x\in i$, no crossing through date $r$, but $x\notin A_i(l)$ has limsup at most $C_{\alpha,\beta}\rho^r$ where $\rho=(1+\sqrt3)/(2\sqrt2)<1$. On the no-crossing event the original label equals $h_l(T^r x)$, whose mean is bounded using (2) there on each of the fixed parity words. Cover the initial range by a bounded number of octaves. The argument permits restriction to any fixed trit class at the cost of its reciprocal relative size.

The opposite difference is negligible for fixed $r$. If $A_i(l)$ contains a cycle there is no crossing. Otherwise every vertex in it exits through the same edge. Hitting its head at some date through $r$ has at most $\sum_{j=0}^r2^j$ possible starting points, by the bound on the number of predecessors. For the condition on a fixed trit class and a fixed parity word, the image progression after the word has modulus a power of three. The fixed-progression density argument of [§2 of the profile](cap-profile.md#2-density-and-finite-parity-information) therefore applies.

With $l=\lfloor cM\rfloor$ and $c>0$ fixed, this proves on every interval $[\alpha M,\beta M)$, for each fixed trit class $e\bmod3$,

$$
 \frac1M \#\{x\in A_i(l)\cap[\alpha M,\beta M):x\equiv e\bmod3\}
 \longrightarrow \frac{d_i}{3}\int_\alpha^\beta Q(c/t)\,dt. \tag{5}
$$

Take the scale limit for each $r$, then let $r\to\infty$. An initial interval of relative length $\alpha$ costs at most $\alpha$, so the lower endpoint may also be zero. In particular $|A_i(l)|/l\to p d_i$.

Every other exit tree inside this true component has size $o(l)$ uniformly over the choice of tree. Its starts crossing by $r$ are bounded in number by $2^{r+1}$, while the remaining vertices belong to the late mismatch set just bounded. For bounded true components the only possible finite component containing the cycle is $A_i(l)$ for sufficiently large $l$. Thus among the finitely many true components meeting $[1,Y]$ only the selected $A_i(l)$ contribute to the normalized energy limit. The union of the others outside those finitely many true components has density $O_B((\log Y)^{-B})$ by §2. Its total normalized squared size is at most its normalized size. This proves the first and second limits of (2).

## 4. Activating a new leaf

For the even cap $y=2u$ with no old predecessor, test the component of $u$ at cap $2u-1$. For each fixed true component $i$, each class $e\bmod3$ and $0<\alpha<\beta$ we have

$$
 \frac1M\#\{u\in[\alpha M,\beta M):
 u\equiv e\bmod3,\ u\in A_i(2u-1)\}
 \longrightarrow \frac{d_i q}{3}(\beta-\alpha). \tag{6}
$$

Partition into finitely many proportional subintervals. On each, squeeze the increasing family $A_i(l)$ between two fixed caps with ratios just below and above the endpoint ratios, then use (5). The supremum defining $Q$ is attained almost surely at a finite date because the mean log slope is negative. None of the possible maxima equals 2 since $3^a=2^{j+1}$ has no solution for $a,j\ge0$. Hence $Q$ is continuous at 2 and the two bounds coincide as the mesh and endpoint slack shrink.

For $u$ satisfying (6) in a selected component, $\Delta_{2u}=2|A_i(2u-1)|+1=4u p d_i+o(u)$. For any other finite component of the same true orbit the increment is $o(u)$ uniformly, by §3. This also covers the unselected types, whose canonical contribution to this increment is zero. The terms from outside the finitely many true components meeting $[1,Y]$ cost $O_B(X^2(\log Y)^{-B})+o_Y(X^2)$ in total since each increment is at most $4u+1$.

In $U_X$ the summation range is $X/2<u\le X$, $u\equiv0\bmod3$. By (6) the weighted contribution after division by $X^2$ tends, per selected component, to

$$
 4p d_i\cdot \frac{q d_i}{3}\int_{1/2}^1 t\,dt
     =\tfrac12 pq d_i^2 .
$$

The sum $W_X$ has two such classes. Let $Y\to\infty$ to finish (2).

## 5. The strict factor and what a local proof would miss

Let $B_{j,a}$ count binary words of length $j$ with $a$ ones for which every nonempty initial segment has slope strictly above 1. Include the empty word. Put

$$
 A=\sum_{j\ge0}\sum_{a=0}^j B_{j,a}3^{-a}.
$$

Decompose the infinite fair walk at its unique maximum. The reversed word before the maximum must have all prefix slopes above 1. The future must stay at or below its initial value, of probability $Q(1)$. Since $p$ is the mean reciprocal maximum, multiplying the prefix probability $2^{-j}$ by $2^j/3^a$ gives $p=Q(1)A$. Also $Q(1)=Q(2)/2$ by taking the first step. Therefore

$$
 \frac{6p}{q}=3A,\qquad
 A_{21}=\frac{20915403082}{10460353203}<2,\qquad
 A_{22}=\frac{62956159210}{31381059609}>2
$$

with $A_r$ the sum through $j=r$. Each level $j\ge1$ is bounded by $\Pr(R_j>1)\le\mathbb E\sqrt{R_j}=\rho^j$. The [exact certificate](cap-growth.json) gives $6.2132453297675\le3A\le6.2132453297676$ using the larger rational ratio $0.966$ for the geometric tail. Thus **any** constant strictly below $3A$ in front of $U_X$ suffices. A bound with equality at $3A$ supplies no conclusion.

There is a concrete obstruction to arguing that a newly attached part has mean size at most two. At cap $y$ count all starts $x\le y$ whose first visit to $y$ occurs by step $r$, with every earlier value strictly below $y$. Include $x=y$. Their mean over even $y$ in a late octave tends to $A_r$. For a length-$j$ path, the reversed word must satisfy the strict prefix slope conditions for all sufficiently large $y$, because the inverse affine values have leading coefficients equal to the reciprocals of those slopes, and none ties 1. Its integrality selects one residue of $y$ modulo $3^a$, of relative frequency $3^{-a}$ also among even $y$. There is no further parity condition since each integral inverse odd step $(2y-1)/3$ is odd, and inverse even steps are doubles. Distinct words and first arrival times count disjoint starts. Already $r=22$ violates the putative mean bound. An upper proof of (1) must use the actual component receiving those starts or cancellations over later caps.

## 6. Exact controls

Run `python atg/cap_growth.py` with Python 3.10 or later. The [sweep](cap_growth.py) compares the component update with independent direct forward replay at all caps through 150 for four maps. It then advances to 131,072 by merging the old incoming and outgoing components at each new vertex. The plant at 5 replaces its edge by a loop. For an odd addend $d$ in place of 1, use $3\nmid(2y-d)$ in $W_X$.

| Map at $X=65\,536$ | Exit $I_X-6U_X$ | Cycle $I_X-6U_X$ | Cycle $I_X-3W_X$ |
| --- | ---: | ---: | ---: |
| $+1$ | −2359966 | 0 | 0 |
| $+1$, plant at 5 | −2359966 | 305822950 | 298624237 |
| $-1$ | −1234849 | 32591377 | 32492134 |
| $+5$ | −181734 | 33531362 | 33333830 |

The exit sign for the actual rule is positive at $X=1\,024$. A pointwise nonpositive inequality at every scale fails. The planted change leaves the exit energies here untouched and creates a large positive cycle discrepancy. Any argument blind to that change needs another ingredient. These are calculations of the finite tests only.

The related [ranked component densities note](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-7f566fad92) uses a different table indexed by odd generation and total clock. Here the rows are the actual finite graph components as the cap increases by one. Local discovery with [Mali's literature CLI](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) included *Collatz strict record source forest*, *Collatz first ascent mass escape*, *maximum first record multiplicity* and *Collatz record staircase*. No priority or Lean claim is made for the paper calculation.
