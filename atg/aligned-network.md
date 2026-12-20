# Exact compression across binary places, including early cap exits

[Window target](../rigidity/hankel-windows.md) · [Three sites](../rigidity/hankel-tensor.md) · [Python replay](aligned_network.py) · [Exact data](aligned-network.json) · [Handoff](handoffs/aligned-network.json)

**Paper result.** There is a strict upper bound for the actual labels across the division between low and high binary places. It holds over any field, without a real or divisibility error, and it includes every early exit test for the finite labels. A separate obstruction below shows why moving the low places of the row index to the other side can lose all the gain.

## The cap is one additional coordinate

Use $T(2x)=x,\ T(2x+1)=3x+2$. At cap $L\ge2$, let $b_L$ be the bit for staying in the box forever, and $c_L$ the bit for reaching 1 or exiting the box. Both are defined on positive integers. On starts above $L$ their values are the respective exit bits $e=0,1$. The true reaches-one bit has no cap.

Let $q=2^r$ and $0\le u<Cq$ for a fixed positive integer $C$. In this section the input is $qa+u$ with $a\ge0$, $qa+u>0$. Set

$$
 z_i=T^i u,\qquad s_i=\sum_{j<i}(z_j\bmod 2),\qquad
 A_i=3^{s_i}2^{r-i}\quad(0\le i\le r).
$$

Here $T(0)=0$ is used only to define coefficients. Evenness of $A_i$ for $i<r$ gives $T^i(qa+u)=A_i a+z_i$. The **entire** truncated outcome goes through one triple

$$
 k(u)=(s_r,z_r,m),\qquad m=\min_{0\le i\le r}\left\lfloor
                      \frac{L-z_i}{A_i}\right\rfloor,\qquad
 f(qa+u)=
 \begin{cases}
 e & a>m,\\
 f(3^{s_r}a+z_r)&a\le m .
 \end{cases} \tag{1}
$$

A visit to 1 cannot be followed by an exit. Hence a later cap test cannot undo an earlier acceptance. For the uncapped invariant bit simply delete $m$. Forgetting the intermediate cap tests and retaining just the final state is in general invalid.

For each $i$ the normalized intercept satisfies

$$
 0\le\frac{z_i}{A_i}
 =\frac uq+\sum_{\substack{1\le h\le i\\z_{h-1}\text{ odd}}}
                 2^{h-1-r}3^{-s_h}<C+1.
$$

Thus $m$ belongs to a list of size at most $(C+2)(r+1)(r+2)/2$ independent of the size of $L$. The list consists of $\lfloor L/(3^s2^{r-i})\rfloor-j$ with $0\le s\le i\le r,\ 0\le j\le C+1$. Also $0\le z_r<(C+1)3^{s_r}$. The parity words of length $r$ are in bijection with inputs modulo $q$, since after $i$ common steps the unresolved binary digit has odd coefficient $3^{s_i}$. Consequently the number of distinct triples is at most

$$
 D_r=\frac{(C+2)(r+1)(r+2)}2
       \sum_{s=0}^r\min\left\{ C\binom rs,(C+1)3^s\right\}
       \le 2^{\rho r+O_C(\log(r+2))}. \tag{2}
$$

Let $H$ denote binary entropy in bits. The exponent is

$$
 \rho=H(p_*)=p_*\log_2 3=0.96538444\ldots,\qquad p_*\in(1/2,1).
$$

Existence and uniqueness follow from strict decrease of $H$ above $1/2$. Bound the terms below $p_*r$ by the second expression in the minimum and those above it by the first. The smaller number $H(\log_3 2)=0.94995552\ldots$ requires another hypothesis. For example, if the only starts needing a nonconstant output satisfy $T^r(qa+u)\ge\lambda(qa+u)$ with fixed $\lambda>0$ and $a\ge1$, we must have $3^{s_r}(a+C+1)\ge\lambda 2^ra$, hence $s_r\ge r\log_3 2-O_{C,\lambda}(1)$. This holds for bad starts in a fixed multiple of the least bad integer for the true bit. It need not hold for the finite labels on arbitrary octaves.

## A network that works at all depths

The binary-place matrix $(f(qa+u))_{a,u}$ factors as a table indexed by $a,k$ times the indicator of $k=k(u)$. Its rank is at most $D_r$ over any field. A wire of size $D_r$ suffices. No large numerical coefficients are required.

There is a recursive implementation. Take $C=1$ and read one more digit $h\in\{0,1\}$ of the input above $u$. For the old high argument put $a=h+2a'$. The new triple is

$$
 y=z+3^sh,\qquad s'=s+(y\bmod 2),\qquad z'=T(y),\qquad
 m'=\min\left(\left\lfloor\frac{m-h}{2}\right\rfloor,
               \left\lfloor\frac{L-z'}{3^{s'}}\right\rfloor\right).
$$

Start at $(0,0,L)$. For three $w$-bit nonnegative inputs $t,j,k$, feed the digits of their **ordinary sum** into this update. The carry lies in $\{0,1,2\}$ and at the end serves as $a$. Give the all-zero input an arbitrary fixed output by extending $f$ to zero consistently with $T(0)=0$. This constructs a tensor train with one site per bit position, containing all three bits in that position. Its bond after $r$ places has size at most $3D_r$. The terminal tensor uses the actual values of $f$ in (1). This representation does not accelerate finding those values.

There is also a bound $3\cdot 2^{w-r}$ on that flattening rank since the remaining inputs enter only by their high sum. Successively factor each unfolding from left to right through a basis of its column space. Each left factor has full column rank, so the next factorization uses exactly the rank of the next unfolding of the original array. Thus one tensor train has **every** bond bounded by

$$
 2^{(\rho/(1+\rho))w+O(\log(w+2))},\qquad
 \rho/(1+\rho)=0.49119369\ldots .
$$

This last rank factorization can use field elements. The direct $3D_r$ construction uses only zeroes and ones. Grouping the three bits at every site is essential to both bounds.

## A strict geometric gain for rows on a progression

At sites $A,B,C'$ use row $a$ and offsets $0\le j,k<q$ respectively. Take distances $AB=AC'=1$, $BC'=\eta$ with $0<\eta<2$. Send $k$ to $B$, compute the triple for $u=j+k$ there using $C=2$, then send it to $A$. The contraction of the two identity wires with the zero-one tables just described gives $f(qa+j+k)$. Every ordinary geometric functional charges at most

$$
              \log_2 D_r+\eta r\le(\rho+\eta)r+O(\log r)
$$

by [A §§3–4](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L583-L909). For $\eta<2(1-\rho)$ this is strictly below $(1+\eta/2)r$, the price of an unrestricted cyclic sum over $q$ letters on that triangle. All local tables and all repeated contractions here are exact, with $G=E=0$. The change in the row stride is decisive. The full-rank proof for consecutive rows does not supply a cyclic sum on this thinner set.

For $t=qa+b$ with all $0\le b<q$, the same algorithm would also send $b$ to $B$. This costs $r$ more. Even if the cost of $k$ were removed, the triangle comparison would no longer give a saving for the small $\eta$ just used. Grouping $b$ together with the offsets silently changes the terminal assignment.

## Why a common filter is a separate requirement

Consider the planted label

$$
 p(x)=1-\mathbf1_{\{3\cdot2^j:j\ge0\}}(x).
$$

Its only failed edge is the shortcut out of 3. In fact an odd image is 2 modulo 3. The binary expansion of a zero of $p$ consists of two consecutive ones and only zeroes elsewhere. A four-state automaton checks this property from the low end by remembering whether it is before, between or after the ones, or has failed. Thus even the triple sum has a bitwise tensor train of bond at most 12, allowing the carry. The same local prefix recursion is valid whenever no path reaches 3 before the prefix ends.

Set $X=64q$. For each $0\le b<q$ the matrix
$(p(qa+b+j))_{64\le a<128,\ 0\le j<q}$ consists of ones with one missing entry, at $qa+b+j=96q$. Its rank is 2 for $q\ge2$. A filter $(v_j)$ kills its rows precisely if

$$
 \sum_jv_j=0,\qquad v_{-b\bmod q}=0.
$$

Any $q-2$ phases still have a common nonzero filter. Any $q-1$ phases together give full column rank. This example has no exceptional units. To test unit examples, plant a stop at 5 and assign its earlier visitors zero. For the actual map the edge at 5 cannot be ignored in a global argument.

### Exact replay

Run `python atg/aligned_network.py` from the repository root with Python 3.10 or later. The [record](aligned-network.json) covers the profile update, cap decision and carries. The following are ranks over $\mathbb F_2$ at $X=4096$, $L=3X$, $q=64$. In the last column the rows range over all $X\le t<2X$.

| Addend and outcome | $b=0$ | Maximum over one $b$ | Consecutive rows |
| --- | ---: | ---: | ---: |
| $+1,\ c_L$ | 1 | 1 | 1 |
| $+1,\ b_L$ | 33 | 35 | 64 |
| $-1,\ c_L$ | 36 | 38 | 64 |
| $+5,\ c_L$ | 40 | 42 | 64 |
| $+1,\ c_L$ with stop at 5 | 36 | 39 | 64 |

The controls use the corresponding shortcut and still have a bounded orbit of 1. At the planted stop every tested prefix starts high enough to avoid 5 throughout its interior. Finite checks do not extend to untested caps.

## What would close the original implication

For the actual $c_{3X}$ it would suffice, for arbitrarily large dyadic $X=64q$, to produce one nonzero filter of length $q$ killing **all** phases. This implies a dependence in the width-$2q$ [window theorem](../rigidity/hankel-windows.md). A fixed nontrivial cycle would supply both unit labels on every large window, forcing full rank and a contradiction. For $b_L$ a suitable $L\ge3X$ at each such scale would likewise rule out divergence. The true bit would give both conclusions. A fixed linear cap fails for the escape question even unconditionally. The missing inference is simultaneous control of the phase kernels using exact global terminal data. Small ranks for each phase and even a uniformly bounded digit network do not imply it.
