# Active rows removed uniformly by real prefix overlap

[Construction and definitions](first-return.md) · [Checker](checks/first_return.py) · [Data](evidence/first_return.json) · [Handoff](handoffs/active-families.json)

**Status.** These are genuine reductions of the finite first-return system. A saved row does not by itself lower the Hankel rank. The remaining system must still be controlled by the [two tests in §3](first-return.md#3-join-overlapping-forward-paths).

## 1. A test that the shorter-clock search really fails

Let $x\ge32$, and suppose its horizon avoids the terminals and stays above or equal to $x$. If the input parities through this horizon begin odd and contain at most two even positions, with no two consecutive, then $x$ is active.

Suppose $T^p x=T^q u$ with $u<x$ and $0\le q\le p$ within the horizon. Remove common final edges until the last two incoming edges differ, retaining the notation $p,q$. We cannot reach $q=0$ by the lower bound on the $x$ prefix. If the $x$ edge is even its preceding edge was odd, so its output is 1 modulo 3. There is only the even predecessor. Thus the last $x$ edge is odd and the $u$ edge is even. The latter's predecessor is twice an output congruent to 2, hence 1 modulo 3. It cannot be $u$ itself since twice the common output exceeds $x$. This forces a second consecutive even input at the end of the $u$ prefix.

Write $\lambda=3/2$ and $e_x,e_u$ for the two even counts. Then

$$
 \lambda^p x/3^{e_x}\le T^p x=T^q u
 \le\lambda^q\big(u/3^{e_u}+1\big)
$$

by summing the additive terms. Since $e_x\le2\le e_u$, either $q<p$ or $e_u>e_x$ contradicts $x\ge32$. Equality of the clocks and counts forces exactly two even inputs in each word. Among all such words the competing one ending in two even inputs has least additive term. Indeed replacing even-odd by odd-even decreases that term from $2/4$ to $1/4$ on the pair, with positive slopes afterward. Thus the smaller input $u$ cannot yield the same output.

## 2. The all-odd launch and two exact joins

Use $r_x=\lfloor\log_2 x\rfloor$. For $x=3\cdot2^k-1$ the first $k$ inputs are odd and the next is even. The first endpoint is $3^{k+1}-1$ at step $k$, followed by half that value. For $k\ge4$ the path never falls below $x$. At every cap containing this prefix the test applies. As $x\equiv2\bmod3$, the [compulsory predecessor](first-return.md#4-which-unresolved-rows-disappear) removes one active row. This already forces $\gg\log L$ removals at every sufficiently large cap.

There is another family with residue **1**. Let $x\equiv4\bmod9$ be active with $r_x\ge5$, the first input odd and at most one even input in the whole prefix. Set

$$
 y=\frac{8x-5}{9},\qquad
 T y=\frac{4x-1}{3},\qquad T^2 y=2x,\qquad T^3 y=x.
$$

The first two inputs are odd and the third is even. Assume $y\ge32$ and $L\ge2x$. The horizon at $y$ contains the first three steps, then part of the original prefix. It has no descent below $y$ and at most two isolated even inputs, so the previous test leaves $y$ active too. The shared real vertex $x$ joins the rows. This covers in particular $x=2^k-1$ with $k\equiv5\bmod6$, $k\ge11$, since $2$ has order 6 modulo 9. All eliminations in both families are simultaneous. Each removed index has a strictly smaller active index in the same component.

## 3. More simultaneous removals with a shorter horizon

Taking $r_x=\max(1,\lfloor\log_2 x\rfloor-2)$ leaves the asymptotic dimension bound unchanged. For each large $r$ choose any two even positions $i,j$ among the first $r$ steps with $i\ge2$, $j\ge\max(5,i+2)$, indexed from zero, and make all other positions odd. The slope at every positive date is greater than 1. The first even input follows at least two odds, the second follows at least four. Hence there is no descent.

The word determines a residue $a\bmod2^r$. Among $x=2^r b+a$ with $4\le b<8$, at least one has $x\equiv2\bmod3$. It has the chosen horizon and passes §1 whenever $8\cdot3^r\le L$, since $T^i x+1\le(3/2)^i(x+1)$. Thus $\gg r^2$ active rows per shell are removed. Summing gives $\gg(\log L)^3$ removals compared with the unjoined system **at that horizon**. The price of shortening the horizon can exceed this gain. In the test at cap 12,288 the full and shortened horizons leave 55 and 100 joined rows respectively.

For fixed $0<c<1$ take $r_x=\max(1,\lfloor c\log_2 x\rfloor)$. In shell $[2^k,2^{k+1})$, an all-odd prefix of that length and $x\equiv2\bmod3$ select $\gg 2^{(1-c)k}$ inputs. They are active if $2^{k+1}(3/2)^{ck}\le L$. Taking the largest such $k$ gives at least

$$
 \gg_c L^{(1-c)/(1+c\log_2(3/2))}
$$

simultaneous removals. The original dimension bound also worsens, as quantified in [§2](first-return.md#2-an-elementary-bound-on-the-number-of-rows). None of these savings pays for all possible residual rows.

The [checker](checks/first_return.py) constructs 350 pairs from the two-even family for $7\le r\le16$ and independently computes the minimum over every inverse clock through each horizon. It also tests the actual graph construction, including signed and planted controls. All claims concern the first-return system here. No corresponding closure at the campaign's separate weighted induction rank is inferred.
