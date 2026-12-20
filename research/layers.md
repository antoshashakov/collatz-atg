# Copying first-exit layers at different strides

[Quantitative comparison](../LEADERBOARD.md) · [Previous construction](anchors.md) · [Exact checks](../checks/layers.py) · [Results](../evidence/layers.json) · [Report](handoffs/layers.json)

**Paper theorem.** Put $X=2^k$, $N=X/32$, $k\ge10$, and choose a common integer $L\ge3X$. For either of the actual finite label matrices, a sum of copied columns has

$$
 16\,\operatorname{rank} Z\le N,\quad Z\ \text{integral},\quad G=0,\qquad
 \|H-Z\|_F=O(N/k^{1/4}). \tag{1}
$$

The last estimate uses [the manuscript synchronization bound](anchors.md#what-is-known-about-pairs). In particular it holds with the cap **exactly** $3X$. The previous upper bound on the norm at that cap was $O(N)$. The cost of shifting and omitting the first-exit masks alone is $O(N^{1-\gamma/2})$, where $\gamma=1-H_2(\log_3 2)=0.05004447\ldots$ and $H_2$ denotes binary entropy. This gives an unconditional polynomial saving for a finite prefix. **The terminal label term still has only the logarithmic saving.**

## 1. Two queries about the same finite graph

Use $T(2a)=a,T(2a+1)=3a+2$. The stay bit $f=b_L$ records that every shortcut iterate is at most $L$. The other bit $f=c_L$ records that the trajectory reaches 1 or exits. Extend $f$ above the cap by its exit value $e$, zero for stay and one for cycle. Once a trajectory reaches 1 its future stays below $L$.

For $X\le x\le 2X+N-2$ put

$$
 g(x)=f(T^k x),\qquad M_t(x)=\mathbf1\{\text{first exit above }L\text{ occurs at }t\}.
$$

The delayed query $g$ ignores *all* earlier exits. This is the freedom that keeps the terminal comparison independent of how high either path went. Exactly

$$
 f(x)=g(x)+\sum_{t=1}^{k}M_t(x)(e-g(x)). \tag{2}
$$

The prefix survival bit $P_k(x)=1-\sum_{t=1}^kM_t(x)$ is also useful. The code stores $b_L$ and $1-c_L$ as the two live bits with exit value zero. Complementing the latter expression gives (2) with the constant absorbed in the base column.

## 2. Rank budget

Set $d=\max(0,k-13)$, $w_0=32$ and for $1\le t\le d$ use the integer powers of two

$$
 w_t=\min\left(64\cdot2^{\lceil\log_2(t(t+1))\rceil},
                 256\cdot2^{\lfloor(k-t-13)/2\rfloor}\right).
$$

Clear just the block of $\log_2 w_t$ bits of the column offset $j$ that starts at bit $t$ (least significant bit numbered zero). Thus
$j_t=j-2^t(\lfloor j/2^t\rfloor\bmod w_t)$.
For row $X\le n<2X$ write $x=n+j,\ x_t=n+j_t$. Use the integral matrix

$$
 Z_{n,j}=g(x_0)+\sum_{t=1}^d M_t(x_t)(e-g(x_t)). \tag{3}
$$

Each $2^t w_t$ divides $N$. At level $t$ only $N/w_t$ distinct column indices remain. The sum of the ranks is therefore at most

$$
 N\left(\frac1{32}+\frac1{64}\sum_{t\ge1}\frac1{t(t+1)}
               +\frac1{256}\sum_{v\ge0}2^{-\lfloor v/2\rfloor}\right)
 =N/16 .
$$

All entries have absolute value at most $1+d$. In particular $b=0$ and any precision works. Computing the address data costs $O(Xk)$ arithmetic operations on integers of $O(k+\log L)$ bits plus the terminal queries. A traversal of the cap graph suffices in $O(L)$ word operations and space. The factors can be stored using the address tables and index rules. Materializing all entries directly takes $O((d+1)XN)$ further word operations.

## 3. Mask cost without a synchronization assumption

Let $s_t$ count odd departures in $t$ steps. There are
$Q_t=\sum_{3^s>2^t}\binom{t}{s}$ residue classes modulo $2^t$ with slope $R_t=3^{s_t}/2^t>1$ by the parity bijection. Put $p_t=Q_t/2^t$ for $t\ge1$, $p_0=1$. The bound $T^t x\le R_t x+(3/2)^t-1$ follows by induction. Since $x<(2+1/32)X$ and $(3/2)^k<(1-1/32)X$, exit by a specified step $t\le k$ with $T^t x>L$ requires $R_t>1$. The same estimate with $5(3/2)^k$ works for the two modified shifts in the checks.

The Bernoulli tilt with parameter $a=\log_3 2$ gives $p_t\le 2^{-\gamma t}$. Indeed every such word has probability $a^s(1-a)^{t-s}\ge2^{-H_2(a)t}$ under the tilted law. For a simpler rational exponent the mean of $\sqrt{R_t}$ gives the upper bound $((1+\sqrt3)/(2\sqrt2))^t<2^{-t/20}$, with the strict inequality verified in the code.

On any one low-$t$ residue class every earlier iterate is an increasing affine function of the quotient. The requirements for first exit at $t$ intersect lower and upper half-lines, so the mask on the class is an interval. The copy shift changes the quotient by less than $w_t$ and preserves that class. At most $2w_t$ arguments can change their mask on the class, even after restricting to any one column's row interval. This proves

$$
 \frac1{XN}\sum_{n,j}|M_t(x)-M_t(x_t)|^2\le
       2w_t\,2^{t-k}p_t.
$$

The omitted masks have disjoint supports, with total fraction at most $\sum_{t>d}^k p_t$. Taking the triangle inequality in the normalized Frobenius norm, the entire mask cost is bounded by

$$
 B_k=\sqrt{\sum_{t=d+1}^k p_t}
       +\sum_{t=1}^d\sqrt{2w_t\,2^{t-k}p_t}
     =O(2^{-\gamma k/2}). \tag{4}
$$

For the last step use $w_t\le256\cdot2^{(k-t)/2}$. After factoring out $2^{-\gamma k/2}$ the summand decays like $2^{-(1/4-\gamma/2)(k-t)}$. The omitted tail contains at most 13 terms.

In particular replacing the constant 1 by a single base column and subtracting the copies of $M_t$ gives an approximation to $H_X(P_k)$ of rank at most $N/16$ with norm error at most $\sqrt{XN}B_k$. No result about long orbits enters this estimate.

## 4. Where the long orbit enters

Set $M_0=1$ solely for indexing the base term. Let

$$
 D_t=\frac1{XN}\sum_{n,j}M_t(x)|g(x)-g(x_t)|^2
 \qquad(0\le t\le d).
$$

Add and subtract $M_t(x)(e-g(x_t))$ for each retained correction in (2). Then (4) and $|e-g|\le1$ give the exact upper estimate

$$
 \frac{\|H-Z\|_F}{\sqrt{XN}}\le B_k+\sum_{t=0}^d\sqrt{D_t}. \tag{5}
$$

A sharper sum can exploit disjoint supports in $D_1,\ldots,D_d$. For the required order even the triangle inequality suffices.

Use $F_m(h)$ from [the merger comparison](anchors.md#what-is-known-about-pairs). For fixed $j$, on each active low-$t$ class the difference of the two iterates at step $t$ is $3^{s_t}\ell$ where $\ell=(j-j_t)/2^t$. The smaller iterate $T^t x_t$ traverses a complete residue system modulo $2^{k-t}$, because the row varies over $2^k$ consecutive integers and $3^{s_t}$ is odd. For the upper bound enlarge the part with $M_t(x)=1$ to the whole class. A balanced merger in the next $k-t$ steps forces equality of the two delayed queries, even after an earlier exit. Thus

$$
 D_t\le p_t \max_{0\le s\le t,\ 0\le\ell<w_t}F_{k-t}(3^s\ell). \tag{6}
$$

For $t=0$ use the full period directly. By [Leen, Theorem 2.11](https://doi.org/10.5281/zenodo.23268751) or [Petojević–Tamura, Theorems 13.19 and 13.49](https://arxiv.org/pdf/2611.39424#page=4), $F_m(h)\ll\sqrt{(1+\log(2+|h|))/(m+1)}$. For $t\le k/2$ use $w_t\le128t(t+1)$ for $t\ge1$, so $\sqrt{D_t}\ll\sqrt{p_t}((t+1)/k)^{1/4}$. For $t>k/2$ just use $\sqrt{p_t}$. Summing proves (1). The finite statements through (6) do not need the manuscript rate.

## 5. Decisive tests

* The [integral determinant criterion](volume.md) needs squared error $<N-r$. Estimate (1) misses this by a large margin. At fixed linear cap, the stay bit actually has full rank for all sufficiently large dyadic scales by the [forced climb](../rigidity/hankel-windows.md). Use a higher cap for a determinant proof of boundedness.
* For large caps $L\ge X^2$, the mask terms vanish exactly since $T^i x+1\le(3/2)^i(x+1)$ for $i\le k$. Then (3) is the ordinary width-32 copy. An extra factor tending to zero in its error would suffice under [the fixed-label pair law W](../rigidity/copy-threshold.md). Indeed each block of 32 splits into two of 16. The squared costs to the two new representatives sum to at most 34 times the squared cost to the first one by the triangle inequality and counting its distance to the second representative. There is no blanket implication from little-oh on an arbitrary sum of layers.
* A separate construction for stay replaces $g$ by **one**. It pays only (4) plus the square root of the proportion, with matrix multiplicity, that survives $k$ steps but exits later. Thus it directly exposes the missing late-exit upper estimate. For the cycle bit the same substitution is just the [all-ones alternative](ones.md). A cap crossing is a success for that bit.

## 6. Checks and controls

Run `python checks/layers.py --check`. The replay computes the signed squared errors by bitset intersections with every cross term. At $X=4096$ it also sums every entry directly. The following cases have $X=65536$, $N=2048$, $L=3X$. The series rule above uses rank at most 96 here. A second finite rule clears seven bits in each of the first four corrections, giving rank at most 128 together with the base.

| Map and target | Width 16 | Series (3) | Four corrections |
|---|---:|---:|---:|
| $3x+1$ stay | 60,684,247 | 45,300,029 | 43,668,601 |
| $3x+1$ cycle | 0 | 0 | 0 |
| $3x-1$ stay | 60,697,577 | 44,892,887 | 43,263,591 |
| $3x-1$ cycle | 54,893,468 | 59,345,208 | 58,952,964 |
| $3x+5$ stay | 61,323,467 | 46,369,463 | 44,782,655 |
| $3x+5$ cycle | 62,406,469 | 58,482,149 | 57,611,421 |
| Planted terminal 5 in $3x+1$, cycle | 60,364,507 | 50,287,247 | 48,911,811 |

All entries in the table are squared Frobenius errors. The planted control changes the label at a low input. At this window exactly one address violates (2) for the planted cycle test, and the checker charges it separately. For $3x-1$ a real nontrivial cycle passes through 5. The deterioration in that row rules out pointwise domination by the new rule. The replay also includes $L=64X$. Selecting widths by a single successful finite test gives no asymptotic theorem.
