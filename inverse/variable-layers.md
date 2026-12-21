# A variable-width construction for the stay matrix

**Paper result.** A binary first-exit correction achieves the same width-dependent upper estimate on **every** cap $L\ge3X$ as for uncorrected columns at high caps. Choose any dyadic block width $32\le w\le N/16$, $X=2^k$, $N=X/32$. For the actual stay label, the construction below has

$$
 \operatorname{rank} Z\le 2N/w,\qquad Z\in\mathbb Z^{X\times N},\qquad
 \epsilon=\frac{\|H_X(f)-Z\|_F^2}{XN}
 \ll\sqrt{\frac{1+\log_2 w}{k}}
 \tag{1}
$$

under the synchronization estimate in the [anchor construction](../research/anchors.md#what-is-known-about-pairs). At $w=32$ this fits $N/16$ even with $L=3X$. The entries of $Z$ lie between $-1$ and $2$.

The remaining term is the change of the delayed stay bit. The [existing width-32 result](../rigidity/layer-pairs.md#3-what-would-now-suffice) gives two sufficient improvements for boundedness at $w=32$. The upper estimate here does not give either of them.

[Binary mask construction](binary-mask.md) · [Variable uncorrected blocks](block-scale.md) · [Original layers](../research/layers.md) · [Width-32 anti-diagonal calculation](../rigidity/layer-pairs.md) · [Replay](binary_mask.py) · [Records](binary_mask.json) · [Handoff](handoffs/variable-layers.json)

## 1. Construction and rank

Let $r=N/w=2^p$, $m=p-4\ge0$, $\ell=\log_2 w$. Let $f$ be the finite stay bit with exit value $e=0$. As in the [initial layer rule](../research/layers.md#1-two-queries-about-the-same-finite-graph), put $g(x)=f(T^k x)$, with the exit convention for $f$ above the cap. For $1\le t\le m$ take

$$
 r_t=\max\{2^{\lfloor(m+t)/2\rfloor},
             2^{p-\lceil\log_2(4t(t+1))\rceil}\},\quad
 w_t=N/r_t,\quad
 j_t=j-2^t(\lfloor j/2^t\rfloor\bmod w_t).
$$

Use the [two-endpoint first-exit test](binary-mask.md#2-keep-a-whole-interval-or-none-of-it)

$$
 C_t(n,j)=M_t(n+j_t)M_t(n+j_t+2^t(w_t-1)),\qquad j_0=w\lfloor j/w\rfloor .
$$

Here $M_t$ is the indicator of a first exit at time $t$. The crucial property is $C_t(n,j)\le M_t(n+j)$. In particular the corrections have disjoint supports, even though their copy strides differ. Use

$$
 Z_{n,j}=g(n+j_0)+\sum_{t=1}^m C_t(n,j)(e-g(n+j_t)).
 \tag{2}
$$

The base has at most $r$ distinct columns. Each correction has at most $r_t$ distinct columns. Their sum is bounded by $3\cdot2^m+r/4\le 7r/16$ using the geometric sum and $\sum 1/(t(t+1))=1$. This gives (1) with room. These are integral representatives with $b=0$, $G=0$ at any precision. Applying a separate even correction is permitted in the lower test.

## 2. Error on actual entries

For $x=n+j$, let $D_0$ be the fraction with $g(x)\ne g(n+j_0)$. Let $D_t$ be the fraction with $M_t(x)=1$ and $g(x)\ne g(n+j_t)$, for $1\le t\le m$. If $\rho$ is the fraction of exits by time $k$ missed by the retained tests, disjointness and $(a+b)^2\le2a^2+2b^2$ give

$$
 \epsilon\le2D_0+2\sum_{t=1}^m D_t+2\rho .
 \tag{3}
$$

The [binary mask bound](binary-mask.md#2-keep-a-whole-interval-or-none-of-it) gives $\rho\ll (1+m)^{-3/2}2^{-\delta m}$, $\delta=1-H_2(\log_3 2)>0$. Enlarging $r_t$ above its geometric value only shrinks the bound on the number of omitted positions. For $m=0$ use the trivial bound one.

For the other terms let $F_a(b)$ be the fraction of complete parity residues missing a balanced meeting by time $a$ for starts separated by $b$. The [layer residue calculation, (6)](../research/layers.md#4-where-the-long-orbit-enters) gives

$$
 D_0\le\max_{0\le j<w} F_k(j),\qquad
 D_t\le p_t\max_{\substack{0\le i\le t\\0\le j<w_t}} F_{k-t}(3^i j)
$$

using the active-residue fraction $p_t$ of the binary mask estimate. In fact a low-$t$ class with no possible first exit contributes zero. On any other class enlarge to the whole class and the smaller image at time $t$ traverses a complete residue system modulo $2^{k-t}$. The difference of the two images is $3^i j$ for one of the stated pairs. The observations after $k$ steps agree if the two images meet at equal times. No condition on intervening exits is imposed for this comparison.

By the cited manuscript estimate, $F_a(b)\ll\sqrt{(1+\log(2+|b|))/(a+1)}$. For $t\le k/2$, $w_t\le8wt(t+1)$ so $D_t\ll p_t\sqrt{(1+\log_2 w+t)/k}$. For larger $t$ sum the exponentially decreasing $p_t$. The mask term is exponentially small for $m\ge k/4$ and otherwise $1+\log_2 w$ is comparable to $k$ for large $k$. This proves (1).

## 3. Anti-diagonal recovery for a whole range of distances

Now measure $\epsilon$ using $E=H_X(f)-Z-G$ for **any** even integral $G$. For $1\le h\le w/16$ we claim

$$
 \frac1X\sum_{X\le z<2X}|g(z+h)-g(z)|\ll\epsilon+2^{-c k}
 \tag{4}
$$

for an absolute $c>0$. The main issue is that a distance $h>1$ can alter the low bits of several correction layers. Single adjacent pairs do not by themselves give this bound.

First fix $1\le d\le w/8$ and $X+N/4\le z<2X+N/2$. There are at least $N/(8w)$ multiples $j_0$ of $w$ in $[0,N-w]$ for which $X\le z-j_0\le2X-1-d$. Indeed the allowable interval runs from $\max(0,z+d-2X+1)$ through $\min(N-w,z-X)$, and $w\le N/16$. For each such multiple compare the cells

$$
 (z+d-j_0,\ j_0+u),\qquad (z-j_0,\ j_0+u+d),
 \qquad 0\le u<w-d .
$$

Both address $x=z+d+u$, so their actual labels agree. For $t\ge\ell$, the two offsets lie within the same aligned $2^t$ group. Thus the two corrected arguments and both endpoints of the first-exit test at time $t$ coincide between the two cells. These layers cancel exactly.

For $t<\ell$ keep only $u$ such that $x$ does not exit through time $\ell-1$. Every such correction is zero by $C_t\le M_t(x)$. **At least $w/8$ choices remain.** Over the full range $0\le u<w$ the $\ell$-bit word is uniform. The chance of an exit through $\ell-1$ is at most

$$
 \frac{(2+1/32)X}{L-(3/2)^k}<\frac34
$$

by stopping the mean-one slope martingale at a crossing. In the full range $x<(2+1/32)X$ by the bounds on $z,d,w$. Discarding the last $d$ choices costs at most $w/8$. This is why the two-endpoint test was used. A copied exit without the endpoint check could be spurious at the common address.

Every remaining pair has residual difference congruent modulo 2 to $g(z)-g(z+d)$, so if the latter is nonzero at least one of the integral residuals costs a squared unit. For fixed $d$, the first cell determines $j_0,u,z$ and the same is true of the second cell. A cell can appear in at most two roles. The number of changed edges at distance $d$ in this extended central region is therefore at most $128\|E\|_F^2/N$.

Finally an omitted $z\in[X,X+N/4)$ can be doubled with its second endpoint, using $d=2h$. For $y=z$ or $z+h$,
$g(2y)=f(T^{k-1}y)$ and $g(y)=f(T^k y)$, so the two agree unless a date $k-1$ or $k$ is outside. The binomial bound on all starts through $4X$ gives $O(X2^{-ck})$ such faults, as in [the delayed shift calculation](../rigidity/layer-pairs.md#2-counting-and-the-lower-boundary). This proves (4).

## 4. The remaining boundedness estimate

At $w=32$ and $d=1$ the anti-diagonal comparison even works for every even offset within a group, since all cleared bit ranges start at index one or higher. In particular (4) at unit distance supplies the delayed variation premise of [the earlier width-32 test](../rigidity/layer-pairs.md#3-what-would-now-suffice). The stay conclusion follows under the fixed-label input W if $\epsilon=o(k^{-1/2})$ on an unbounded sequence, or by one-point transport if $\sum_i\sqrt{k_i}\epsilon_{k_i}<\infty$ with $2k_i\le k_{i+1}\le8k_i$ and nondecreasing caps. The established $O(k^{-1/2})$ control does not give either condition. An upper estimate must use the actual stay bit after a missed merger, including when both starts flow into a single smaller origin.

The [binary mask replay](binary_mask.py) checks the support and squared error inequalities at several widths. It includes signed controls and a change of terminal at 5. A planted terminal is outside the internal stay-bit argument. The analytic rate in (1) uses the synchronization input, and the finite results do not assume that rate.
