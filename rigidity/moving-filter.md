# A moving binary recurrence can recover every adjacent disagreement

**New paper deduction.** For a binary invariant label, allow a separate affine recurrence on each high interval, with arbitrary width $D$ and taps changing between intervals. One failed row can be charged at most **14 times** when recovering all the adjacent disagreements in a prescribed lower octave. Neither the number of taps nor the maximum irreducible multiplicity enters this constant. The higher interval is $D$ times larger. The cost relative to its length still depends on $D$.

This builds on the [four-tap predictor and one-power lifting argument](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-06a325f652). A single large power lift of a high-multiplicity polynomial can give a large tap count in one residue. Here the factors are handled in decreasing multiplicity groups. At each step a different dilated version of the same orbit identity is available. The resulting decoder is supported in a block of length $16D$, including for dense filters.

[Exact finite certificates](evidence/moving_filter.json) · [Independent binary linear solve](checks/moving_filter.py) · [Handoff](handoffs/moving-filter.json)

## 1. The estimate and its direction

Take a binary $f$ satisfying $f(Tm)=f(m)$ with $T(2n)=n$, $T(2n+1)=3n+2$. Use $\mathbb F_2$ arithmetic. The only identities used in decoding are

$$
 f(2m)=f(m),\qquad f(8m+4)=f(8m+5).
$$

The last pair meets at $3m+2$ after three steps. Let $S$ shift forward by 1. For dyadic $X\ge8$ and any power of two $D\ge1$, choose a nonzero $P_0\in\mathbb F_2[z]$ with $\deg P_0<D$ and $c\in\mathbb F_2$. Write

$$
 e(n)=(P_0(S)f)(n)+c,\quad
 J=[DX-D,\ 2DX+8D)\cap\mathbb Z,\quad
 M=\#\{n\in J:e(n)\ne0\}.
$$

**Theorem.** The count of adjacent changes satisfies

$$
 \Delta_X :=\#\{m\in [X,2X):f(m)\ne f(m+1)\}\ \le\ 14M. \tag{1}
$$

Equivalently, if even one low edge changes, the $D$ columns of consecutive translates on $J$ admit no exact affine dependence over $\mathbb F_2$. The same estimate controls rows deleted adversarially to induce such a dependence. This is local in the low octave and does not require a limiting law. We make no claim that 14 is optimal.

## 2. A polynomial identity with support below $16D$

Write $P_0=z^u P$, $P(0)=1$, and $F=(1+z)P$. The degree of $F$ is at most $D$. For each $0\le r<8$ define $T_r=z^{Dr}(1+z^D)$. We will find $W_r$ divisible by $1+z$, of degree less than $16D$, and polynomials $U_a$ with

$$
 T_r= W_r P+
 \sum_{a=1,2,4,\ldots,D} z^{4a}(1+z^a)U_a(z^{8a}). \tag{2}
$$

Every summand on the right will have degree less than $16D$. A zero term is always allowed. For $r=4$ the single term at $a=D$ with $U_D=1$ already works, with $W_4=0$.

Factor $F=\prod_i p_i^{m_i}$ into distinct monic irreducibles, writing $d_i=\deg p_i$. There is no factor $z$. In the component $\mathbb F_2[z]/(p_i^{m_i})$, every $2^j$-th power with $2^j\ge m_i$ is determined by the underlying residue modulo $p_i$. In fact, two polynomials agreeing there have $2^j$-th powers differing by a multiple of $p_i^{2^j}$. In the residue field itself raising to $2^j$ is invertible.

Start with the remainder $T_r$ and work down through $a=D,D/2,\ldots,1$. At step $a$ the remainder is already zero modulo $p_i^{m_i}$ for $m_i>a$. On $a/2<m_i\le a$ it is an $a$-th power of a polynomial because $T_r$ and all terms used so far have exponents divisible by $a$. Choose $U_a$ as follows.

1. For $m_i>a$ require $p_i^{\lceil m_i/(8a)\rceil}\mid U_a$. This makes $U_a(z^{8a})=U_a(z)^{8a}$ zero in each such component.
2. For $a/2<m_i\le a$ specify $U_a$ modulo $p_i$ so that $z^{4a}(1+z^a)U_a(z)^{8a}$ equals the remainder there. For $p_i\ne z+1$ the multiplier is a unit and the power map is bijective. For $p_i=z+1$ the remainder vanishes at 1 throughout, so prescribe zero. The new term and the remainder are both $a$-th powers. Agreement modulo $p_i$ therefore gives agreement modulo $p_i^{m_i}$.

By the polynomial Chinese remainder theorem $U_a$ can have degree less than

$$
 L_a=\sum_{m_i>a}\left\lceil\frac{m_i}{8a}\right\rceil d_i
     +\sum_{a/2<m_i\le a}d_i .
$$

Use zero if no constraint occurs. Since $8a\lceil m_i/(8a)\rceil\le m_i+8a\le9m_i$ for $m_i>a$ and $8a<16m_i$ for $a/2<m_i$, we have $8aL_a\le16\deg F\le16D$. The new term has degree at most $8a(L_a-1)+5a<16D$ when nonzero. Add this term to the remainder before proceeding to the next $a$.

At the end every component is zero. The remainder is divisible by $F$, hence has the form $W_rP$ with $1+z\mid W_r$. Its degree is less than $16D$, so $\deg W_r<16D$ as required. This completes (2).

## 3. Decode without a factor for the number of taps

Apply (2) with $z=S$ at $8Dt$. The left side gives $f(8t+r)+f(8t+r+1)$ by repeated halving. A term from $U_a$ pairs values at

$$
 8Dt+a(8j+4),\qquad 8Dt+a(8j+5).
$$

Halve both by the power of two $a$ and use the collision at residues 4 and 5. Each pair vanishes. Since $W_r(1)=0$, the constant in $e$ cancels as well. We obtain an exact identity

$$
 f(8t+r)+f(8t+r+1)
 = \sum_{j\in\operatorname{supp}(W_r)} e(8Dt-u+j). \tag{3}
$$

Take $X/8\le t<X/4$. All queries lie in $J$ since $u<D$ and $0\le j<16D$. At fixed $r$ each query position occurs for at most two different $t$, by spacing $8D$. There are only seven contributing residues because $W_4=0$. Counting nonzero right sides proves (1).

For a separate predictor $g$ with $E$ edited inputs on $J+[0,D-1]$ and $M_g$ residual failures on $J$, one may use $M\le M_g+\operatorname{wt}(P_0) E$, where the weight is the number of nonzero taps. The uniform factor 14 concerns residual rows. This extra input-edit factor should not be discarded.

## 4. From a mixed-error approximation to both official steps

For each $X=2^k$ choose any such $D=D_k$ and form $A=(f(n+i))_{n\in J,\ 0\le i<D}$. A sufficient open theorem for the reaches-one bit is

$$
 \sum_{k\ge3} \frac{M_k}{2^k}<\infty, \tag{4}
$$

where $M_k$ counts failures of some nontrivial affine relation on the $D_k$ columns. The relation, width and constant can all change at each $k$. The normalization is by **the low octave length** $2^k$, so the failed fraction on the high interval must be correspondingly smaller at greater widths.

By (1) this implies summability of $\Delta_{2^k}/2^k$. Partition $[1,2^i)$ into octaves and exchange the two nonnegative sums. Each octave has total weight $\sum_{i>k}2^{-i}=2^{-k}$. The endpoint of the closed interval costs at most $2^{-i}$. This gives [`SummableAdjChanges`, lines 443–448](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterionBase.lean&raw=1). The campaign’s [`not_both_pos_upper_density_of_summable_adj`, line 1402](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterionBasin.lean&raw=1) precludes two colours of positive upper density. A failure of either official step supplies just those two colours by the [same ledger input used on lines 102–110](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterion.lean&raw=1). Thus (4) implies both steps.

In particular a rank budget $r<D$ with $q(D-r)>br$ and a [two-error approximation](mixed-rank.md) to $A$ gives a homogeneous relation on all rows with maximum entry error at most $\delta_D=1/(4D\cdot D!)$. Under failure, for **every** choice of those parameters, as $k$ varies the exceptional counts must fail (4). A weighted sum of Frobenius errors $\sum_k \|E_k\|_F^2/(\delta_{D_k}^2 2^k)<\infty$ would suffice. The tolerance becomes very small for large $D$.

**First test and failure mode.** If the only input is the number of distinct normalized columns on rows $n\equiv0\bmod D$, record the actual query positions in (3). They need not be multiples of $D$. The known count on aligned rows does not give (4). The [finite examples](evidence/moving_filter.json) supply explicit taps for direct testing. Also, in the map $3x+5$ the nonconstant bit $5\mid x$ has recurrence $1+S^5$ and the collision at $(4,5)$ fails. Exact coefficients matter.

The [independent checker](checks/moving_filter.py) uses an unrestricted binary linear solve on the degree range in (2), without implementing the primary-factor induction. It checks 1,112 polynomial identities for all masks with constant term 1 at widths $1,2,4,8$ and tests (3) on six finite cap inputs including leading shifts, constants and a high repeated factor. Run `python rigidity/checks/moving_filter.py --check`. These are checks on a paper theorem. There is no new Lean claim and no proof of (4).
