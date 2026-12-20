# A single bad integer forces linear Hankel rank on every late octave

**Paper theorem.** For any nonconstant shortcut-invariant binary label, the matrix of consecutive shifts on each sufficiently large interval $[X,2X)$ has full column rank over **every field** up to width $\lfloor X/32\rfloor$. A local version needs only five affine identities and two differently labelled integers in the interval. It applies to exact, computable finite labels separately for the cycle and escape questions.

This gives a new lower-bound argument in this investigation. It requires no density or entropy theorem. It does not give the upper bound that would exclude an exceptional integer. See [the ATG mixed-error test](hankel-precision.md), [general progressions and shorter intervals](hankel-progressions.md), [exact checks](checks/hankel.py) and [handoff](handoffs/hankel-windows.json).

## 1. The local lemma

Use $T(2u)=u$, $T(2u+1)=3u+2$. An integer is called a unit here if it is prime to 3. Fix an integer $X\ge512$, set $N=\lfloor X/32\rfloor$ and form

$$
 H_X(f)=(f(n+j))_{\ X\le n<2X,\ 0\le j<N},\qquad
 I=[X+N-1,2X-1]\cap\mathbb Z.
$$

**Theorem 1.** Let $K$ be any field. Suppose $f$ takes values in $K$ and $f(y)=f(Ty)$ for every edge with both ends in $[1,3X]$. If $f$ assumes two different values on the units of $I$, then $H_X(f)$ has rank $N$ over $K$.

Only the following equalities with displayed arguments in $I$ are needed, one row for each pair.

| First input | Second input | Reason |
|---|---|---|
| $2t+1$ | $3t+2$ | One shortcut |
| $3t+1$ | $4t+1$ | The latter goes through $6t+2$ to the former |
| $4t+1$ | $6t+2$ | One shortcut |
| $3t+2$ | $4t+2$ | The latter goes through $2t+1$ to the former |
| $4t+2$ | $6t+4$ | Both reach $3t+2$ |

For the second row $4t+1\le2X-1$ gives $6t+2\le3X$. All intermediate points in the table are positive and at most $3X$.

### Proof, step 1. Extend any dependence to a two-sided recurrence

Assume some linear combination of the columns vanishes, with first and last nonzero coefficients at $l$ and $u$. Put $d=u-l$. If $d=0$, $f$ vanishes on $I$, impossible. Otherwise the relation reads

$$
 c_0 f(y)+c_1 f(y+1)+\cdots+c_d f(y+d)=0
 \quad (X+l\le y\le2X-1+l),\qquad c_0 c_d\ne0.
$$

Extend these values to a sequence $g:\mathbb Z\to K$ by the same recurrence in both directions. It agrees with $f$ at least on $I$, since it agrees throughout $[X+l,2X-1+u]$. Its translates span a space of dimension at most $d$.

For any positive stride and any offset, the corresponding subsequence has translate dimension at most $d$, by applying the subsequence map to the original span. The difference of two such subsequences therefore has dimension at most $2d$. A two-sided sequence with translate dimension at most $D$ that vanishes at $D$ consecutive indices vanishes identically. To see this, apply Cayley–Hamilton to the invertible shift restricted to its translate span. The resulting recurrence is reversible.

For each row $(pt+a,qt+b)$ of the table, $p<q$, both arguments belong to $I$ throughout the integer interval

$$
 \left\lceil \frac{X+N-1-a}{p}\right\rceil
 \le t\le
 \left\lfloor \frac{2X-1-b}{q}\right\rfloor .
$$

It has at least $X/12-N/2-2\ge2(N-1)$ terms. This follows by taking the smallest value $1/12$ of $2/q-1/p$ in the table and bounding the endpoint losses. Each identity for $g$ now extends to **all** integer $t$. No trajectory at a negative integer has been used.

### Proof, step 2. Two substitutions force a constant

Define $A(t)=g(3t+1)$ and $B(t)=g(3t+2)$. The table gives

$$
 A(t)=B(2t),\qquad B(t)=A(2t+1),\qquad B(t)=g(2t+1).
$$

Consequently

$$
 B(4t+2)=B(t), \qquad B(3t)=g(6t+1)=A(2t)=B(4t). \tag{1}
$$

**Rigidity lemma.** Any two-sided sequence $B$ of finite translate dimension over any field satisfying (1) is constant.

Let $V$ be the span of all translates of $B$. Use $S h(t)=h(t+1)$ and $D_a h(t)=h(at)$. The shift is invertible on $V$. The operators $D_a$ need not preserve an arbitrary translate space, so the next checks matter.

* From $D_4 S^2 B=B$ we get $D_4 S^{4j+2}B=S^jB$ for every integer $j$. Thus $D_4 V$ contains $V$ and finite dimension makes $D_4$ an automorphism of $V$. It follows that the $S^{4j+2}B$ span $V$. Applying $S^{-2}$ shows that the $S^{4j}B$ also span $V$.
* Now $D_3 S^{3j}B=S^j D_3 B=S^j D_4 B=D_4 S^{4j}B$. These images span $V$, so $D_3$ is also an automorphism.
* Commutation gives $D_4 D_3 S^2 B=D_3 D_4 S^2 B=D_3 B=D_4 B$. Cancel $D_4$ in $V$ to obtain $D_3 S^2 B=B$.

Both substitutions $t\mapsto4t+2$ and $t\mapsto3t+2$ now preserve $B$. Their two compositions give $B(12t+8)=B(12t+10)$. The operator $D_{12}S^8$ is injective on $V$, so $S^2B=B$. Since $B(4t+2)=B(t)$, $B$ is constant. This proves the lemma.

It follows that $A$ and $B$ are the same constant. This contradicts the two unit labels on $I$ and proves Theorem 1.

## 2. A fixed exception supplies both labels on every late scale

**Theorem 2.** If $f$ is a nonconstant invariant binary label on the positive integers, then Theorem 1 applies on every sufficiently large octave, including every sufficiently large integer $X$. For a label invariant only above a fixed threshold the same reasoning works if both colours have a unit representative above that threshold.

For exact invariance, a label present at any positive integer is present at a unit. Halve down to an odd number and take one odd shortcut. Fix a unit $z$ of either colour. All $2^j z$ have that colour. For $X$ large, choose $j$ with $X\le 2^jz<2X$. If this lies in $I$, use it. Otherwise it lies below $X+N-1$. There is a fixed large $h$ such that

$$
 z'=\frac{2^h z-1}{3}
$$

is an odd unit. Indeed $2$ generates the units modulo 9, so one can take $2^h z\equiv4\bmod9$. Its shortcut image is $2^{h-1}z$. For $j\ge h$ the same colour is therefore present at

$$
 2^{j+2-h}z'=\frac43\,2^jz\,(1-1/(2^h z)).
$$

Choose $2^h z\ge16$. This lies between $5X/4$ and $11X/8$, safely inside $I$. Apply this to both colours. In the finite-defect case all ingredients can be chosen above the defect threshold. The proof of Theorem 1 uses only the table, whose intermediate points also tend to infinity with $X$.

For the true reaches-one bit, a single escaping orbit or a single nontrivial cycle gives colour 0 alongside the known colour 1. Thus on failure the full rank statement holds without an exceptional sequence of octaves. Since the same proof works over every field, the integer row lattice is all of $\mathbb Z^N$ by Smith normal form. This last fact alone gives no bound on the size of an integral left inverse.

## 3. Separate computable targets for the two official steps

For a cap $L\ge3X$, follow each orbit until it leaves $[1,L]$ or repeats a state. One of these happens in at most $L$ transitions from an initial state in the box.

| Label | Value 1 | Value 0 |
|---|---|---|
| $b_L$ | The orbit remains in the box forever | The orbit leaves the box |
| $c_L$ | It leaves or reaches 1 | It enters a cycle in the box disjoint from 1 |

Each label is invariant on every internal edge. Both are 1 at the trivial cycle. Their values for starts outside the box can be set to 0 and 1 respectively. No finite timeout is treated as evidence of a divergent orbit.

**Corollary.**

1. `NoNontrivialCycle` holds if and only if for arbitrarily large dyadic $X$ the rank of $H_X(c_{3X})$ is below $N$ over some field.
2. `NoDivergentOrbit` holds if and only if for arbitrarily large dyadic $X$ there is a finite cap $L\ge3X$ for which the rank of $H_X(b_L)$ is below $N$ over some field.

If the corresponding conclusion holds, the first matrix is all ones, or in the second case choose $L$ above the maxima of all the finitely many orbits tested in the matrix. Conversely fix one hypothetical bad input. For a nontrivial cycle, use a unit on that cycle. For divergence, use a unit in the escaping component. The construction in §2 supplies unit representatives in $I$ of both colours. In the cycle case all the paths down from the representatives to their fixed cycles stay inside the cap for large $X$. In the escape case all representatives of the escaping component exit every finite cap, and the chosen representatives of 1 stay inside. Theorem 1 contradicts the claimed deficiency. The shortcut’s cycle and boundedness statements imply the official ones by restoring the omitted even steps.

**Exact obstruction to a small escape cap.** For $X=2^k$, $k\ge9$, the unit $x=3\cdot2^{k-1}-1$ is in $I$. Its first $k-1$ shortcuts are odd and $T^{k-1}x=3^k-1$. The unit $5X/4$ never exceeds $3X$ and reaches 1. Thus for **every** cap $3X\le L<3^k-1$, $H_X(b_L)$ has full column rank, independently of the answer to Collatz. Every fixed linear cap fails. A successful proof needs a much higher cap, an adaptive choice justified by a theorem, or the cycle target instead.

## 4. Comparison and tests

The [adaptive affine rank theorem](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineRankAdaptive.lean&raw=1) allows superlogarithmically sparse adversarial row errors for any fixed set of distinct normalized binary columns. The new theorem allows linearly many **consecutive translates** and every late octave, with exact rows. These are different strengths. [Earlier trajectory Hankel tests](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-50077c0580) use successive times on a single trajectory. Here the independent variable is the starting integer. [Monks’ arithmetic progression theorem](https://monks.scranton.edu/content/pubs/SufficiencyRev4.pdf) and the [automaticity argument](https://rstation.ai/problems/collatz/papers/64) give useful global comparisons. The proof above is local.

The first negative control replaces $3x+1$ by $3x+5$. Divisibility by 5 is then an invariant of period 5. Its matrix has rank 5 once both dimensions reach 5. The table of affine identities genuinely uses the unit shift in $3x+1$. In particular one cannot import the high rank from just the form of the multiplicative coefficients. Conversely, any fixed defect that preserves both colours at large units also forces high rank here. An upper bound based only on the five identities cannot distinguish such a planted defect from a true counterexample.

Run `python rigidity/checks/hankel.py --check`. The [record](evidence/hankel.json) includes every pivot offset, the lengths used for propagation, and 448 tiny label assignments. At $X=4096$ the two tested escape caps $3X,20X$ both give rank 128 over $\mathbb F_2$. The finite cycle label gives rank 1 for $3x+1$ and 128 for the $3x-1$ control, while the multiples-of-five control gives rank 5. The finite ranks test the argument. They make no assertion at untested caps or heights.
