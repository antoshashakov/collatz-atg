# Paying for a long terminal shift with changes at shorter scales

**Constructive estimate.** In the [first-exit approximation](../research/layers.md), replacing a terminal comparison by a single segment bound costs a factor $2^t$ at depth $t$. Here the same matrix admits an upper estimate by changes on decimated lists, with no such factor. The saving is conditional on a stronger bound for those changes. This does not supply that bound.

[First derivative test](layer-pairs.md) · [Transport to the two goals](local-transport.md) · [Checks](checks/dyadic_terminal.py) · [Data](evidence/dyadic_terminal.json) · [Handoff](handoffs/dyadic-terminal.json)

## 1. One cap for all lists

Let $X=2^k$, $N=X/32$, $k\ge13$ and $L\ge3X$. Use the shortcut $T(2z)=z,\ T(2z+1)=3z+2$. Let $f$ be either the stay or the cycle bit at $L$, extended by its exit value $e$ above $L$. Use rows $X\le n<2X$, columns $0\le j<N$, address $x=n+j$, mask $M_t(x)$ for first exit at date $t$, and the series widths $w_t$, retained depths $1\le t\le d=k-13$ and offsets $j_t$ of [§2 of the construction](../research/layers.md#2-rank-budget). Write
$$
 x_t=n+j_t,\qquad x-x_t=2^t a_t,\qquad
 a_t=\lfloor j/2^t\rfloor\bmod w_t,\qquad w_0=32 .
$$
For $0\le i\le d$ define
$$
 X_i=X/2^i,\quad I_i=[X_i,\lfloor(2X+N-2)/2^i\rfloor]\cap\mathbb Z,\quad
 g_i(y)=f(T^{k-i}y).
$$
The delay ignores all earlier exits. In particular $g_i(2z)=g_{i+1}(z)$ exactly, so every list is obtained by decimating $g_0$ with step $2^i$. The cap stays **fixed at $L$** even on a short list. Put
$$
 V_i=X_i^{-1}\#\{v\in I_i:v>X_i,\ g_i(v)\ne g_i(v-1)\}.
$$
Let $V_i^\mathrm{o}$ count only the changes with $v$ odd, with the same denominator.

The target is $H_{n,j}=f(x)$ and the integral approximant is
$$
 Z_{n,j}=g_0(x_0)+\sum_{t=1}^d M_t(x_t)(e-g_0(x_t)).
$$
Write $A_k=\eta^2/(XN)$ for $\eta=\|H-Z\|_F$. The rank is at most $N/16$, there is no divisibility error and $b=0$ works at any precision, including $q\ge4\log_2N+4$. The decimated lists take $O(X)$ additional work and space after the original $O(Xk)$ address operations and terminal queries. A direct graph traversal for the latter costs $O(L)$ word operations and space.

## 2. Decimation estimate

Use the average $\mathbb E$ over all $XN$ cells. Write $M_0=1$ for the base term, $D_t=\mathbb E M_t(x)|g_0(x)-g_0(x_t)|$ and $m_t=\mathbb E|M_t(x)-M_t(x_t)|$. As in [the prefix calculation](../research/layers.md#3-mask-cost-without-a-synchronization-assumption),
$$
 Q_t=\sum_{3^s>2^t}\binom ts,\qquad
 p_t=Q_t/2^t\le 2^{-\gamma t},\qquad
 \gamma=1-H_2(\log_3 2)>1/20
$$
for $t\ge1$. At most $Q_t$ low-$t$ residue classes can exit at $t$. Let $B_k$ be the normalized mask bound in that calculation. It satisfies $\sum_{t=1}^d m_t\le B_k^2\ll X^{-\gamma}$.

For every integer $0\le h\le d$,
$$
 \boxed{
 D_0\le31V_0,\quad
 \sum_{t=1}^d D_t
 \le \sum_{t=h+1}^d p_t+\sum_{t=1}^h m_t+
  2\sum_{i=0}^{h-1}V_i^\mathrm{o}
  +\sum_{t=1}^h(w_t-1)p_t V_t .} \tag{1}
$$

**Proof.** For the base comparison each changed edge can be crossed by at most 31 starts per column. For $t>h$ charge all starts that exit at $t$, at most a $p_t$ fraction since a column contains complete residue periods. For $1\le t\le h$ discard mask mismatches at cost at most $m_t$. Keep cells with **both** $M_t(x)=1$ and $M_t(x_t)=1$.

On a retained comparison use the two chains $y_i=\lfloor x/2^i\rfloor$ and $y_i'=\lfloor x_t/2^i\rfloor$ through level $t$. Every $y_i,y_i'$ lies in $I_i$. By the exact decimation identity, a change from $g_i(y_i)$ to $g_{i+1}(y_{i+1})$ requires $y_i$ odd and a changed edge at $y_i$. The same holds on the other arm.

Fix the column $j$ and level $i<h$. Among **all** retained comparisons at depths $t>i$, the left endpoints $x$ are distinct. The first-exit date determines $t$, and $x$ then determines $n$. The right endpoints $x_t$ are distinct as well. Their own first-exit date determines $t$, hence $j_t$ and then $n$. Each relevant changed edge is therefore charged at most $2^i$ times per arm over all those depths together. Dividing by $X$ gives the cost $2V_i^\mathrm{o}$. This is where retaining only actual first exits on both arms matters.

At level $t$ the two quotients differ by $a_t$. If their values disagree, the intervening segment crosses a changed edge of $g_t$. For any given edge there are at most $a_t$ possible left quotients $y_t$. For each quotient at most $Q_t$ low residues can belong to the mask. Dividing by $X$ gives cost at most $(w_t-1)p_t V_t$. Summing proves (1).

## 3. Consequences for boundedness

Combining (1) with [the disjoint true-mask bound](layer-pairs.md#4-a-constructive-bound-in-the-other-direction) gives
$$
 A_k\le3(B_k^2+D_0+\sum_{t=1}^d D_t)
 \ll X^{-\gamma}+\mathbf1_{h<d} 2^{-\gamma h}+\sum_{i=0}^h V_i . \tag{2}
$$
Here $\sup_t w_t p_t<\infty$ by the series widths. For the stay bit the [actual residual criterion](layer-pairs.md#3-what-would-now-suffice) gives the following sufficient estimates.

* If $V_i=O((k-i)^{-1/2-\epsilon})$ uniformly at the chosen cap for $0\le i\le h=\lceil(1/2+\epsilon)\log_2(k)/\gamma\rceil$, then $A_k\ll(1+\log k)k^{-1/2-\epsilon}$. At nondecreasing caps this gives $\sum A_k/\sqrt k<\infty$ and hence `noDivergentOrbit` via [one-point transport](local-transport.md). The rate $k^{-1/2}$ alone loses a logarithm here. The direct merger bound already gives $A_k=O(k^{-1/2})$.
* If $V_i\ll 2^{-\zeta(k-i)}$ to $h=\lfloor\zeta k/(\gamma+\zeta)\rfloor$ for a fixed $\zeta>0$, the geometric sum gives $A_k\ll 2^{-\gamma\zeta k/(\gamma+\zeta)}$. Consequently $\eta\ll N X^{-\gamma\zeta/(2(\gamma+\zeta))}$. For instance $\zeta=1/100$ gives $\eta\ll N X^{-1/240}$. The [single-list segment estimate](layer-pairs.md#4-a-constructive-bound-in-the-other-direction) would only give $A_k\ll X^{-\gamma/100}(1+k)^{2\gamma}$. The new hypothesis concerns several scales. Neither bound reaches the generic $\eta\le N^{1/3}/2$ target. Any power suffices here through the specialized criterion.
* If $L$ is so large that every $M_t$ vanishes through $k$, then $A_k=D_0\le31V_0$ directly. There is no need to change scale in that case.

The unresolved estimate is suppression of actual changes in the delayed stay bit. Its [absolute deficit](../research/late.md) provides a different test that needs no extra logarithmic savings or transport inputs.

## 4. Exact comparison counts

Run `python rigidity/checks/dyadic_terminal.py --check`. For $k=16$ and the series widths the script reconstructs all the decimated lists and checks the identity along both chains at every retained pair, the disjointness of the two sets of starting arguments within their respective arms, the charge bounds for each individual column and every choice of $h$ in (1). It cross-checks the phase and mask counts against [the original report](../evidence/layers.json).

| Stay case | Changes by level | $XN\sum_{t\ge1}D_t$ | Discarded disagreements | Total arm charges | Total final-segment charges |
|---|---|---:|---:|---:|---:|
| $+1,\ L=3X$ | 14117, 5217, 1721, 530 | 12602434 | 164096 | 18390900 | 3804770 |
| $+1,\ L=64X$ | 1496, 338, 76, 12 | 0 | 0 | 0 | 0 |
| $-1,\ L=3X$ | 13940, 5074, 1696, 482 | 12507632 | 162920 | 19215696 | 3622780 |
| $+5,\ L=3X$ | 20718, 7504, 2496, 730 | 12671518 | 173744 | 33804372 | 3977578 |

The charges at $h=d$ can exceed the actual disagreements because two changes can cancel. The script also checks the second label, including the artificial terminal 5. That terminal can invalidate the exact mask expansion of $H$. The estimate (1) uses the delayed array alone and still holds. Its survival on these controls shows why an arithmetic input about the real terminal values remains necessary.
