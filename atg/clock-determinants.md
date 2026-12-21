# Testing the same clock table at 2 and at 3

**Boundedness only. Paper result.** This is an additional finite restriction in the [late trace upper](late-trace.md). It uses the two places of the **same actual odd path**. The decisive upper on the surviving columns is open.

## 1. A determinant test with no Diophantine input

Let $y_i>0$ be positive odd integers with $2^{e_i}y_{i+1}=3y_i+1$, and put

$$
 t_0=0,\qquad t_{i+1}=t_i+e_i,\qquad
 b_i=2^{t_i}/3^i,\qquad a_i=b_i y_i.
$$

Choose consecutive sample dates $J=[u,v]\cap\mathbb Z$, $h\ge0$, $g\ge1$ with $u\ge h+1$ and with data through date $v+g$. Let $D=h+g$, $|J|\ge D+2$. For $-h\le s<g$ define an integral row
$$
 R_s(j)=2^{t_{j+s}-t_j-m_s},\qquad
 m_s=\min_{j\in J}(t_{j+s}-t_j),\qquad j\in J.
$$
Use $m_g$ defined by the same minimum. In particular $R_0=1$. Let $V$ be the rational row span of these $D$ rows and $H(V)$ the Euclidean norm of the primitive integral Plücker vector of $V$. For independent rows, this is the square root of the sum of squares of their maximal minors divided by the gcd of those minors. A rational basis suffices in general, after clearing denominators. Let $Y=(y_j)_{j\in J}$.

The following alternative is exact. At least one item must hold.

1. The Hankel matrix $(b_{j+s})_{-h-1\le s<g,\ u<j\le v}$ has rank less than $D+1$.
2. One has
$$
       3^h 2^{m_g}
       \le H(V)\ \operatorname{dist}_2(Y,V_{\mathbb R})
       \le H(V)\ \|Y-\bar y\mathbf 1\|_2,                         \tag{1}
$$
where $\bar y$ is the ordinary mean on $J$.

The test can be run entirely on a word of gaps and a height bound. One may replace the last factor by $\sqrt{|J|}\max_{j\in J}y_j$, or test the sharper expression directly. The rank in item 1 can be computed by multiplying rows and columns by nonzero rationals so that the entries are just the powers of two given by the definition of $R_s$ with the extra past row included. This test is adapted from the common-minor argument of [ATG, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518), using distinct substitutions on the two local copies.

### Proof

Taking $h$ steps in the past and $g$ steps in the future gives **two simultaneous congruences for one row**,
$$
 y_j\equiv\sum_{r=1}^{h}3^{r-1}2^{t_{j-r}-t_j}\pmod {3^h},
 \qquad
 y_j\equiv-\sum_{r=0}^{g-1}3^{-1-r}2^{t_{j+r}-t_j}
                          \pmod {2^{m_g}}.                        \tag{2}
$$
Indeed $a_{i+1}-a_i=b_i/3$. Telescope from $j-h$ to $j$ at 3 and from $j$ to $j+g$ at 2, always dividing by $b_j$. Both discarded endpoint terms have at least the stated valuations. Every summand row on the right of either congruence belongs to $V$. Let $w$ be the primitive integral Plücker vector. Since $w$ wedges to zero with every row in $V$, **every coordinate** of $w\wedge Y$ is divisible by $3^h2^{m_g}$, even if the displayed rows have nontrivial common minor factors.

Suppose the Hankel matrix has full rank. Then $Y\notin V$. Otherwise expressing $Y$ in the rows $R_s$ and multiplying each column by $b_j$ gives fixed rational $c_s$ with
$$
 a_j=\sum_{s=-h}^{g-1}c_s b_{j+s}
 \qquad(j\in J).
$$
Subtract consecutive equations. For $u<j\le v$ this gives a relation on the stated Hankel matrix with Laurent polynomial
$$
 (1-z^{-1})\sum_s c_s z^s-z^{-1}/3 .
$$
Its value at $z=1$ is $-1/3$, so this relation is nontrivial. This contradicts full rank. Hence $w\wedge Y$ is nonzero, its norm is at least the modulus and equals $H(V)$ times the distance in (1). The constant row belongs to $V$, proving the remaining inequality.

## 2. What this removes

Fix any choice of windows as in §1. In the positive sums of [the late upper (2)](late-trace.md#1-the-finite-test), read each legal inverse word forward, obtaining its actual intermediate $y_j$'s. A path used there to detect a small origin $x\le2M$ has pairwise distinct states through the relevant depths. It satisfies
$$
      0<y_j\le (2M+1)(3/2)^j.
$$
Consequently one can intersect all retained words with the following **clock-only** tests, without changing that upper bound. Whenever the augmented Hankel test has full rank,
$$
 3^h 2^{m_g}\le H(V)\sqrt{|J|}(2M+1)(3/2)^v.                      \tag{3}
$$
Any separate valid upper on the spread of the $y_j$'s improves (3). For example, for a legal prefix through a first passage one can use the initial cap for all the internal dates. An upper on the resulting still smaller positive column sums giving $U_D\to0$ on a subsequence would imply [boundedness](../research/late.md). This asks for the genuine order statistic of those columns. If the $y_j$ are known, (2) itself can be checked more directly. Formula (3) is useful as a family test only when the row volume can be bounded before computing the actual states.

**What about rank deficiency?** No fixed finite number of translates of $b_j$ is linearly dependent on an entire escaping tail. Indeed a nontrivial relation, after clearing $3^j$ and shifting the initial date, gives a recurrence
$$
 c_d2^{t_{j+d}}=-\sum_{i=0}^{d-1}c_i2^{t_{j+i}},\quad c_d\ne0 .
$$
It bounds $2^{e_{j+d-1}}$ by $\sum_{i<d}|c_i/c_d|$. Hence there are finitely many possibilities for each gap on the tail. After division by $2^{t_{j+d-1}}$, the previous $d-1$ gaps determine the next one. The gaps are eventually periodic. If a tail has period $p$ with gap sum $T$, its values $p$ dates apart have identical forward gap sequences. Their difference multiplied by $3^{np}/2^{nT}$ must be integral at every $n$, forcing equality. This contradicts escape. The same argument covers $d=1$ with empty past. A relation with just one nonzero term is impossible.

This proves eventual full rank for every fixed width as the right end of the sample increases. It gives no useful joint bound when the width and the sample both grow and the cutoff is made before a cap crossing. The other difficulty is the height. A direct Hadamard upper on $H(V)$ can already exceed the whole modulus for variable clocks.

## 3. Dropping consecutive dates and proving nonvanishing locally

There is a stronger version for arbitrary sampled dates $J$ with all the neighboring clocks below defined. The span $V$ may be enlarged by any chosen rational rows, using its new primitive vector $w$. No condition on $|J|$ is needed other than enough coordinates for the following tests. For two auxiliary vectors put
$$
 I_g(j)=\mathbf 1_{\{t_{j+g}-t_j=m_g\}},\qquad
 L_h(j)=(-1)^{t_{j-h-1}-t_j}.
$$

* If $w\wedge I_g\ne0$ modulo 2 then the minimum 2-adic valuation of $w\wedge Y$ is **exactly** $m_g$.
* If $w\wedge L_h\ne0$ modulo 3 then the minimum 3-adic valuation of $w\wedge Y$ is **exactly** $h$.

Either test therefore suffices for (1) without the Hankel condition. Moreover, if a nonzero coordinate of $w\wedge Y$ is known to exist, the modulus in (1) gains a factor of 2 when the first local test vanishes and a factor of 3 when the second does.

To prove this, keep the endpoint terms omitted from (2). After wedging with $w$ and dividing by $2^{m_g}$ at 2 the remaining row is
$$
 3^{-g}2^{t_{j+g}-t_j-m_g} y_{j+g}.
$$
All its endpoint values are odd. At 3 divide by $3^h$ to get the row $2^{t_{j-h}-t_j} y_{j-h}$. Here $y_{j-h}\equiv 2^{-e_{j-h-1}}\pmod3$ by the previous odd step. Since $2\equiv-1\pmod3$, its residue is the claimed $L_h(j)$. This argument uses reduction of the **primitive** exterior product. Reducing the displayed rows before dividing out common factors can lose the first nonzero digit.

### An integral form of the test

For any integer vector $c$ perpendicular to $V$, one may instead use $c\cdot I_g$ and $c\cdot L_h$ to detect nonzero $c\cdot Y$. Under either nonzero local test, a physical path satisfies
$$
 \max_{j\in J}y_j-\min_{j\in J}y_j
     \ge \frac{2\cdot 3^h 2^{m_g}}{\sum_{j\in J}|c_j|}.          \tag{4}
$$
Indeed the dot product version of (2) has the same divisibility, and $\sum c_j=0$. One may implement (4) using only the selected integer relation. This is useful for families with sparse linear dependencies. For example take samples in pairs of two, with
$$
 R_s(j_1)+R_s(j_2)=R_s(j_3)+R_s(j_4)
 \quad (-h\le s<g).
$$
If the number of minima of the next clock has different parity on the two sides, (4) requires spread at least $3^h2^{m_g}/2$. The same conclusion holds for differing sums of the preceding signs modulo 3. The two clock pairs need not coincide as histories. This exploits a sum of histories even when all individual histories differ.

## 4. Exact tests and a limit on possible proofs

[Replay](clock_determinants.py) · [Integer tables](clock-determinants.json) · [Handoff](handoffs/clock-determinants.json)

Run `python -B atg/clock_determinants.py`. For $x=27$ the four dates $3,7,2,6$ with $h=1,g=2$ have distinct clock columns
$$
 \begin{pmatrix}
 2&1&1&2\\
 1&1&1&1\\
 1&2&1&2
 \end{pmatrix},
 \qquad Y=(47,121,31,161).
$$
The first two columns and the last two have the same sum. The preceding signs give a nonzero trit, and $47+121-31-161=-24$ is a nonzero multiple of $3\cdot 2^2=12$.

The complete replay uses 129 positive odd inputs and five choices of $(h,g)$ for each odd rule. It checks all maximal minors of each basis by exact elimination. In the genuine case 305 out of 645 bases have nontrivial gcd. There are 485 full extended Hankel ranks and 531 nonzero wedges. In 236 tests the wedge is nonzero and (1) admits at least one extra prime factor. For the first double local witness at $h=g=2$, starting from $9$, $H(V)^2=34375$, the modulus is $144$ and the squared wedge norm is $580608=28\cdot144^2$.

For the odd addends $-1$ and $+5$, the test of the genuine leading digits fails in 378 and 400 cases. In both cases the preceding sign should be multiplied by the actual addend modulo 3. The divisibility argument itself still works when the corresponding congruence sums are multiplied by the new addend. For the [planted escape at 5](../research/exit-block.md#4-arithmetic-controls), all odd gaps are one, the extra Hankel test loses rank and the two predicted local expansions fail as a pair.

Here is a further obstruction to an elementary linear test. Suppose one tries to choose an integer combination of individual branch equations
$$
 \sum_{j=u}^{v-1}\lambda_j(2^{e_j}y_{j+1}-3y_j)=\sum_{j=u}^{v-1}\lambda_j
$$
whose left side has coefficient vector perpendicular to $V$ and whose right side is a small nonzero integer. For $-h\le s\le g$ let $S_s=\sum_{j=u}^{v-1}\lambda_j2^{t_{j+s}-t_j}$. Perpendicularity gives $S_{s+1}=3S_s$ for $-h\le s<g$. Indeed the term moved forward from $j$ to $j+1$ gains the factor $2^{e_j}$. As $S_{-h}$ is dyadic and $2^{m_g}$ divides $S_g$, $S_0=\sum_j\lambda_j$ is already divisible by **the whole modulus**. This attempt to force a contradiction from a small positive sum fails for reasons visible in the clocks alone.

### Prior work

The related [Hankel bound for rational powers and marked words](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a17f5fd28f) uses a common rational power and a short interval. The [tilted trace local tests](../inverse/dual-divisibility.md) concern a sum over inverse words. Here the rows are the individual shifted powers of two of an unrestricted physical word. The common places calculation is elementary. Its remaining bottleneck is an upper on the appropriate primitive volume or a way to force sufficiently many useful relations such as (4).

[Mali's local search](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) used *Collatz Hankel rank clocks numerator determinant inverse trits*, *Collatz Hankel clock matrix trit inverse*, *Collatz mixed Fourier long parity blocks arbitrary lengths geometric drift*, *Collatz Pisot Mahler powers Syracuse fractional* and *Collatz Corvaja Zannier gcd numerator*. Exploratory queries also covered *Collatz adjacent integers balanced merger density*, *Collatz singular limiting clock phase distribution*, *Collatz Syracuse gaps one two bounded valuation*, *Collatz path sparsity inverse growth binary* and *Collatz word complexity low entropy divergent*. These searches are incomplete.
