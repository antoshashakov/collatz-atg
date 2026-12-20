# From dyadic minor costs to adjacent changes

**Paper theorem for arbitrary finite labels.** For a binary string satisfying the internal shortcut equations, a small relative mixed error of low effective rank forces few changes in a smaller octave. Neither a bound on the sizes of the two summands nor a synchronization estimate is needed. The [relative error theorem](relative-volume.md) then tests all ranks at once by comparing multiplicative and additive frequencies.

[Arithmetic volume](mixed-volume.md) · [Finite checks](relative_volume.py) · [Record](relative_volume.json) · [Handoff](handoffs/local-period.json)

## 1. The finite statement

Let $X=2^k$, $N=X/32$, $H_{n,j}=f(n+j)$ for $X\le n<2X$ and $0\le j<N$. Assume $f:\mathbb N_{>0}\to\{0,1\}$ agrees on endpoints of every shortcut edge internal to $[1,3X]$. Write

$$
 H=Z+G+E,\qquad \operatorname{rank} Z\le r,\qquad
 G\in 2^q\mathbb Z^{X\times N},\qquad
 \epsilon=\frac{\|E\|_F^2}{XN}.
$$

Assume $q\ge1$ and $2^\beta$ clears every minor of $Z$. For $2^b Z$ integral one can always take $\beta=br$. Set $J=r+\lfloor\beta/q\rfloor$. Choose a dyadic integer $M\ge16$ satisfying

$$
 J\le M/8,\qquad (2\sqrt M)^J\le2^M.
 \tag{1}
$$

One may take $M=O((J+1)\log(2J+2))$, for instance the next power of two at or above $16(J+1)\lceil\log_2(2J+2)\rceil$. Put $B=256 M^2$ and $Y=X/B$. Assume $Y\ge2^{20} M$. Let $D_Y$ count $Y\le n<2Y-1$ with $f(n+1)\ne f(n)$. Then

$$
 \boxed{\quad \frac{D_Y}{Y}\ll M^3(\log M)^2\epsilon.\quad}
 \tag{2}
$$

All constants are absolute. The positions of the changed bits may be adversarial and both the decomposition and label can change with $X$. This estimate uses the binary characteristic only in the extraction of short reversible sequences. Its dependence on the sign and additive shift appears in §4.

## 2. A local cost and a reversible extension

In any submatrix with $M$ columns and at least $M$ rows, full rank over $\mathbb F_2$ costs squared error strictly greater than $M/64$. Select an odd $M$-minor. If the error norm were at most $\sqrt M/8$, the [truncated minor inequality (2)](mixed-volume.md#3-a-truncated-determinant-at-one-finite-place) on that block would give

$$
 1\le\sum_{j\le J}{M\choose j}(2\sqrt M)^j 8^{j-M}
    \le 2^M(2\sqrt M)^J 8^{J-M}<1,
$$

using (1). This estimate holds even at $q=1$.

For a Hankel patch with entries $f(x+i+j)$, $-32M\le i\le32M$, $0\le j<M$, a column dependence over $\mathbb F_2$ gives a two-sided binary sequence $g$ of translate dimension below $M$ agreeing with $f(x+t)$ for $|t|\le24M$. Indeed restrict the dependence to its first and last nonzero coefficients. A single term gives the zero extension. Otherwise it gives a reversible recurrence through the entire inner interval, which can be continued both ways. These are the [local Hankel extension and uniqueness arguments](../rigidity/hankel-windows.md#proof-step-1-extend-any-dependence-to-a-two-sided-recurrence). We will also use that two subsequences of such sequences agreeing for $2M$ consecutive indices agree on every integer. Their difference has translate dimension at most $2M$, and its invertible shift supplies a reversible recurrence by Cayley–Hamilton.

## 3. Transfer to several dilates of the same input

Take $u=\log_2 M$, $v=\lceil\log_3(2M)\rceil$. For each integer $Y\le n<2Y$ consider the centres

$$
 x=\lambda n,\qquad \lambda=2^i3^j,\qquad
 0\le i\le u+1,\quad 0\le j\le v+1.
$$

Here $\lambda<36M^2$ so $x<X$. For a given centre choose a power of two $c$ with $cx\in[X,2X)$. If $cx<X+N/4$, double $c$ once more. This gives

$$
 X+N/4\le cx < 2X+N/2,\qquad c\le2B .
$$

The extra doubling makes the entire high patch available with many different splits into row and column. Indeed $|c(i'+j')|\le66BM\le N/16$ for $-32M\le i'\le32M$, $0\le j'<M$. For at least $N/8$ integer choices of $h$ the selected row and column indices
$$
 (cx-h+ci',\ h+cj')
$$
all lie in the original matrix. One may take
$\max(0,cx-2X+1+32cM)\le h\le\min(N-1-cM,cx-X-32cM)$.
Their entries are $f(c(x+i'+j'))=f(x+i'+j')$ by internal halving.

For fixed $\lambda$, at most three powers $c$ occur as $n$ runs through its octave. For fixed $c,i',j'$ the displayed map from $(n,h)$ to the selected position is injective. Thus summing the squared errors of all these placements costs at most $3(64M+1)M\|E\|_F^2$. A centre of full local rank costs more than $(N/8)(M/64)$ by §2. For this $\lambda$, the proportion of bad $n$ is therefore $O(BM\epsilon)$. Taking the union over the $O((\log M)^2)$ dilates gives precisely the budget in (2).

## 4. Why the remaining local sequence is constant

Fix a good $n$ and write $g_\lambda$ for the extension at $\lambda n$. First note two restrictions on a sequence $g$ of translate dimension below $M$ over $\mathbb F_2$.

* Its shift has a period dividing $M$ times an odd integer.
* The power of 3 in this period is at most $3M/2$.

For a proof, factor the characteristic polynomial of the invertible shift on the translate span into powers of monic irreducibles of degrees $d_i$. Each irreducible divides $t^{2^{d_i}-1}-1$ by the order of the multiplicative group of the corresponding finite field. For $P=\operatorname{lcm}_i(2^{d_i}-1)$, the polynomial $(t^P-1)^M=t^{PM}-1$ kills the shift, since all multiplicities are at most $M$. If $d_i$ is even then $3^{v_3(2^{d_i}-1)}=3^{1+v_3(d_i/2)}\le3M/2$ by successive cubing of 4 and the geometric sum for factors prime to 3. Odd $d_i$ contribute no factor of 3. The zero sequence can use period one.

Internal doubling and the extension principle give

$$
 g_\lambda(t)=g_{2\lambda}(2t)
$$

for all integers $t$ whenever the two indices occur. The initial agreement on $|t|\le2M$ is sufficient. Iterating $u$ times shows that each $g_\lambda$ with $i\in\{0,1\}$ has an odd period, including for $j=v+1$.

For $i\in\{0,1\}$ and $j\le v$, the shortcut rule and internal doubling give

$$
 g_\lambda(t)=g_{3\lambda}(3t+1)
 \tag{3}
$$

when $\lambda n+t$ is odd and $|t|\le 4M$. The two subsequences on this parity agree at more than $2M$ consecutive indices of the parity, hence agree on that parity everywhere. Both sides have an odd period, so translating by a common odd period gives (3) for **every** $t$. Iterating $v$ times, the sequences with $\lambda=1,2,3,6$ each have period coprime to 6. Indeed the terminal sequence is sampled with stride $3^v$ and every power of 3 in its period divides $3^v$.

Finally use (3) before or after doubling to get

$$
 g_1(t)=g_6(6t+2)=g_6(6t+1).
$$

The residues $6t+1$ exhaust a period of $g_6$. This forces $g_6$ and $g_1$ constant. In particular $f(n)=f(n+1)$, proving (2).

For the odd rule $3x+d$ the two offsets at the last step would be $2d$ and $d$. Either sign of the unit shift still gives constancy. A shift of five leaves period five, as realized by the invariant divisibility bit. For the negative unit shift the later application would need its own predecessor and cap results. The decimation argument alone cannot distinguish the known cycles.

## 5. Use and limits

A generic full-rank test sees a squared error of order $M$ on one small minor. Here each changed edge in the smaller octave must encounter many expensive placements of at least one patch. The proof loses $B$ because a dilated subprogression can concentrate the errors. It uses the full range of offsets of the original overlapping matrix. The [relative theorem](relative-volume.md) uses the small change count to bound the rank needed to approximate a label with two positive proportions.

For $r$ proportional to $N$ the lower octave in this argument is unavailable. The [copied columns](../research/anchors.md) remain outside this range. The next useful construction would lower the rank at that relative error, or show that the weighted error of these overlapping placements is much smaller than its worst-case bound. A proof that only estimates a global error without any rank or placement information would miss both requirements.
