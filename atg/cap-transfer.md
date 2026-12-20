# Which cap increments contribute to the signed comparison?

[Neighboring caps](cap-growth.md) · [Integer replay](cap_transfer.py) · [Data](cap-transfer.json) · [Handoff](handoffs/cap-transfer.json)

This analysis gives a one-sided finite estimate with a short inverse-word truncation. It rules out a specific possible shortcut to the upper bound in [the signed graph test](cap-growth.md#1-the-graph-and-the-target). At order $X^2$, all the loss from closing large exit trees is negligible. Incoming branches lasting longer than $r$ carry at most a geometrically small fraction of the weighted growth. Even the first 22 steps exceed the proposed factor 6 when paired with the actual receiving sizes of a positive-density component.

## 1. What moves at one cap

Use either $S_D$ or $S_C$ as in [the graph definition](cap-growth.md#1-the-graph-and-the-target). At every positive $y$ put

* $A_y$ equal to the size of the old exit tree whose deleted edge has head $y$, plus one for $y$ itself. Take $A_y=1$ when there is no such tree.
* $A_y(r)$ equal to the number of $x\le y$ for which the first arrival at $y$ occurs through date $r$, with every previous value below $y$. Include $x=y$. Thus $1\le A_y(r)\le A_y$.
* For even $y$, $B_y$ equal to the size of the old component containing $y/2$ if it is of the selected type and is **different from** the tree exiting at $y$. Otherwise put $B_y=0$. Also put $B_y=0$ for odd $y$.

Let $a=A_y-1$. The old tree, if present, is unique since the only possible earlier predecessor is $(2y-1)/3$. At an odd $y$ the outgoing edge is deleted and the exit energy increases by $2a+1$. At an even $y$ there are three possibilities.

| Old component of $y/2$ | Change to exit energy | Change to nontrivial cycle energy |
| --- | ---: | ---: |
| Different exit tree of size $b$ | $2A_y b+2a+1$ | $0$ |
| Component with cycle, size $b$ | $-a^2$ | $2A_y b+A_y^2$ for a nontrivial cycle, otherwise $0$ |
| Same tree exiting at $y$ | $-a^2$ | $A_y^2$ for a newly formed nontrivial cycle, otherwise $0$ |

In the last row a cycle is formed. For an odd activation the cycle change is zero. In particular the components that disappear from the exit forest contribute a negative term **only** in the exit test.

Let $\mathcal H_X$ consist of the even $y\in(X,2X]$ in the last two rows of the table and define

$$
 R_X=\sum_{y\in\mathcal H_X} A_y^2+
     \sum_{X<y\le2X}(2A_y-1),\qquad
 L_X(r)=2\sum_{X<y\le2X} A_y(r)B_y .
$$

The first sum is the cost of the times when a set of previously open vertices and the new one become bounded inside the cap. The exact table gives the following finite inequality, with $I_X=S(2X)-S(X)$,

$$
 \left|I_X-L_X(r)-2\sum_{X<y\le2X}(A_y-A_y(r))B_y\right|
 \le R_X. \tag{1}
$$

## 2. The error in the table is negligible

We claim $R_X=o(X^2)$. This step uses only the [component-size profile](cap-growth.md#3-a-large-finite-component-inside-a-true-component) and elementary counting.

First sum. The groups of $A_y$ vertices at the indicated caps are pairwise disjoint. Every vertex in one of them stays forever in that cap. Hence their total size is at most $2X$. The maximum of their sizes is $o(X)$. Indeed $S_D(l)/l^2$ has a limit, so $S_D(y)-S_D(y-1)=o(y^2)$, and this difference is exactly $-(A_y-1)^2$ on $\mathcal H_X$. This bounds the sum of their squares by $o(X^2)$.

Second sum. Each start contributes only once per distinct record height. Up to height $2X$ a single path has $O(X^\beta)$ such records for an absolute $\beta<1$. To see this, take its initial segment ending before the first repeat or exit from $[1,2X]$. All values in the segment are distinct. Put $k=\log_2(2X)$ and ignore at most $k$ final positions. The positions whose next $k$ shortcut steps have more than $3k/5$ odd departures number at most $2^{kH_2(3/5)}$ by the parity bijection. Every other position has $k$-step image at most $3^{3k/5}+(3/2)^k$, and these images are distinct. All exponents are strictly below one in base $2^k$. This is the [reciprocal packing argument](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path) applied to the records. Summing over the starts gives $O(X^{1+\beta})$.

## 3. The weighted contribution of short incoming branches

Use $p,q,V$ and the positive ballot sums $A_r,A$ of [the signed test](cap-growth.md#5-the-strict-factor-and-what-a-local-proof-would-miss). Here $A_r$ **without** an argument denotes a scalar ballot sum, while $A_y(r)$ is a count at one cap. For every fixed $r$,

$$
 \frac{L_X(r)}{X^2}\longrightarrow \tfrac32 pq V A_r,\qquad
 \frac{2}{X^2}\sum_{X<y\le2X}(A_y-A_y(r))B_y
 \longrightarrow \tfrac32 pq V(A-A_r). \tag{2}
$$

For all large $y$ the truncated count is a fixed function of $y\bmod 3^r$. Indeed the reversed strict slope conditions and the inverse congruence for each word are those proved in the ballot calculation. Its mean over the trit classes is $A_r$. We can apply (6) of [the cap growth proof](cap-growth.md#4-activating-a-new-leaf) to **each fixed class modulo $3^r$** for $u=y/2$, and hence for $y$. The argument is unchanged. After a fixed parity word, the image progression still has modulus a power of three. In the late mismatch bound the cost of conditioning on any one of these classes is at most the fixed factor $3^r$.

One additional case needs checking because (6) was applied there at caps with no older predecessor. If $u$ lies in the tree exiting at $y$, that tree is absorbed on adding $y$. Its size is $o(X)$ uniformly by §2, so suppressing it in $B_y$ has no effect on the limit with $A_y(r)\le2^{r+1}$. For a fixed selected component $i$, the canonical receiving size is $2u p d_i+o(u)$. Its incidence in each trit class of $u$ has limiting relative frequency $q d_i$. The other sizes contribute negligibly as in the proof of (6). Weighting by $4u$ on $X/2<u\le X$ gives the first limit in (2), since $4\int_{1/2}^1 t\,dt=3/2$. Now use $R_X=o(X^2)$ in (1) and $3p^2=(3/2)pq A$ to obtain the second limit.

In particular an explicit upper bound from the truncation is

$$
 I_X\le L_X(r)+
 \left(\frac{3\rho^{r+1}}{2(1-\rho)}+o_r(1)\right)X^2,\qquad
 \rho=\frac{1+\sqrt3}{2\sqrt2}<1. \tag{3}
$$

This is uniform in the selected type since $p,q,V\le1$. The small term in the scale limit is not an effective finite tolerance. Equation (1) gives the fully finite estimate. The tail charge in (1) has a positive sign, and its limiting coefficient in (2) is exact.

## 4. Implication for an upper construction

The terms $L_X(r)$ can use any fixed inverse-word cutoff, while $B_y$ is the **actual old receiving component**. The normalized difference $L_X(r)-3 A_r U_X$ tends to zero after division by $X^2$. At $r=22$, $3A_{22}>6$. Thus if the receiving components have a positive contribution $V$, the short branches by themselves already exceed $6U_X$ by a constant times $X^2$. Neither discarding longer branches nor subtracting all negative absorption terms will establish (1) of the signed test.

A concrete alternative sufficient upper is $L_X(22)\le6U_X+o(X^2)$ along an unbounded sequence. This prices only a bounded trit function against the old receiving sizes. It would force $V=0$ by (2), then both the corresponding rank-one upper and the selected official step by [the conversion in §2](cap-growth.md#2-what-is-proved). The indicator that the old component has the selected type is essential. The same comparison using the true cycle of 1 as the selected type would fail by positive predecessor density.

The receiving-size correlation is the part still lacking a proof. The local inverse-word calculation is valid even with a nontrivial component. It cannot eliminate that component.

## 5. Exact replay

Run `python atg/cap_transfer.py`. From each start through $2X$ the [code](cap_transfer.py) directly counts new strict records through 22 steps. Independently the graph sweep computes the full incoming and receiving sizes. It checks both residuals at every cap in the octave and their sums in (1). At $X=16\,384$ the [data](cap-transfer.json) give

| Rule | Type | Short term $L_X(22)$ | Additional incoming term | Signed residual | $I_X$ |
| --- | --- | ---: | ---: | ---: | ---: |
| $+1$ | Exit | 288004 | 1296 | −123051 | 166249 |
| $+1$ | Nontrivial cycle | 0 | 0 | 0 | 0 |
| Plant at 5 | Nontrivial cycle | 242640394 | 4489288 | 170618 | 247300300 |
| $-1$ | Nontrivial cycle | 65548096 | 2697986 | 288825 | 68534907 |
| $+5$ | Nontrivial cycle | 76129196 | 3734688 | 1428695 | 81292579 |

The exit residual at this finite scale is large compared with the short term. An asymptotic statement of order $o(X^2)$ is consistent with that observation and supplies no finite relative tolerance.
