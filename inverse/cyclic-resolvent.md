# A common-denominator construction at a trit modulus

**Status.** A second attempt at the actual mixed upper estimate. The real approximation, the common-denominator identity, the transfer through a low-period completion and the obstructions are paper proofs. The required completion for unbounded windows is open. Simply discarding the denominator or assuming that a pre-Hankel pole of rank one keeps rank one after taking shifts gives incorrect conclusions.

## 1. Real approximation to the actual Hankel table

Let $X=2^k\ge512$, $N=X/32$ and $L\ge4X$. Let $f$ be either finite label in [the local Hankel paper](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps), or its complement. For an input $m$ in the window put $u=\operatorname{oddpart}(m)$ and $t=3u+1$. The image $t/2$ is below $4X$. Thus $f(m)=f(y_*)$ with $y_*=\operatorname{oddpart}(t)$ an odd unit at three.

Take $Q=3^M>\max(3(2X+N)+1,L)$, $P=2\cdot3^{M-1}$, an integer $d\ge2$, $A=2^d$ and $D=A^P-1$. Write $\ell(z)$ for the unique index $0\le\ell<P$ with $2^{\ell(z)}\equiv z\bmod Q$ for a unit $z$. For odd units $y\le L$ define $e(t,y)\in[1,P]$ by

$$
 2^{e(t,y)}y\equiv t\pmod Q,\qquad
 K_{ty}=\sum_{a\ge1,\ 2^ay\equiv t\bmod Q} A^{-a}
      =\frac{A^{P-e(t,y)}}D .
$$

The following scalar, applied to $m=n+j$, constructs a rational table directly on the requested sliding windows,

$$
 F(m)=t^d\sum_{y\le L,\ y\ {\rm odd\ unit}}\frac{f(y)}{y^d}K_{ty}.
 \tag{1}
$$

It satisfies $0\le F(m)-f(m)\le 2(t/Q)^d$. Indeed the literal solutions $2^ay=t$ contribute exactly the label. All other pairs give distinct integers $t+jQ$, $j\ge1$, by unique odd part. Bound the remaining sum using $\sum_{j\ge1}j^{-d}\le2$. The inequality is independent of the number of terminal labels.

For example, the case $X=512$, $L=2048$, $Q=3^9$, $d=16$ has Frobenius error below $1/10^9$ by this estimate alone. The other precision condition is a different matter.

## 2. What survives at the finite places

The kernel $K$ is a submatrix of the inverse of $AI-U$, where $U$ is the cyclic permutation of the logarithm indices, with row and column order chosen so the displacement is $e-1$. The cyclic geometric series proves this formula and $\det(AI-U)=D$. Complementary minors therefore show that **every minor of $K$ has denominator dividing $D$**. This is the shared-quotient saving suggested by [the BSD construction](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L705-L732), at the level of the evaluation matrix.

Two other facts hold on the actual sample.

1. If $2^g t<Q$, then $P-e(t,y)>g$. Otherwise $2^{P-e}t\equiv y\bmod Q$ forces literal equality, impossible since the left side is even and $y$ odd. Since $D$ is odd, $v_2(F(m))\ge dg$. These are rational valuations.
2. The ratio $2^{P-e}t/y$ equals one modulo $Q$ at three. Hence $D F(m)\equiv\sum_y f(y)\pmod{3^{M+v_3(d)}}$. This would be a constant polynomial in every sliding window. But the denominator has **exactly** $v_3(D)=M+v_3(d)$, by lifting the powers of four. Division consumes the entire guaranteed precision.

### First decisive failure after summing labels

At a prime $p\mid D$, $p>L$, reduction of $D F(m)$ gives

$$
 \Phi_p(m)\,C_p(f),\qquad
 \Phi_p(m)=t^d A^{-\ell(t)},\qquad
 C_p(f)=\sum_y f(y)y^{-d} A^{\ell(y)}\quad\bmod p .
 \tag{2}
$$

Before shifting, the numerator factors through one direction at this prime. After shifting, the matrix of $\Phi_p(n+j)$ need not have low rank. In the example of §1, the prime $p=39051073$ gives order $P$ to $A$. Direct modular elimination gives rank 16 for the numerator table even on the $3x+1$ cycle label, whose actual rank is one. Thus a 16-minor of (1) has denominator with valuation $16v_p(D)$. Charging this prime once after the shift would lose a factor of 16 in the exponent. The [replay](resolvent.py) also evaluates the exit, $3x-1$ and $3x+5$ controls.

## 3. A construction that removes high-period poles before shifting

We change the sampling to an odd progression, for which the local implication can be proved directly. This avoids a factor from extracting the odd part of the **starting** input. The alternative hypothesis is sufficient for the same two official steps.

Write $k\ge24$, $X=2^k$, $N=X/32$. Use $X\le n<8X$, $0\le j<N$, $m=n+j$ and the labels

$$
 h(m)=1-f(3m+2)=1-f(2m+1).
$$

Take $L\ge32X$. Here $f$ is either $c_L$ or $b_L$. Let $t_m=2(3m+2)<50X$ and $g(y)=1-f(y)$ for odd units $y\le25X$. Halving shows $h(m)=g(\operatorname{oddpart}(t_m))$. The artificial factor two need not itself occur in the cap.

**Parameters.** Set $d=2$, $A=4$, $b=10k$, $s=40k$, and take $Q=3^M>64X2^s$. Let $P$ and $D$ be as above. Choose the smallest $R=2\cdot3^{a-1}\ge40k$, so $R<120k$ and $R\mid P$. Put $D_0=4^R-1$ and $D_1=D/D_0$.

**Dictionary.** At each $i=\ell(y)$ with $y$ a positive odd unit through $25X$, set $d_i$ to the nearest integer to $2^b g(y)/y^2$. Other coefficients are zero except for permitted fillers. A filler is an integer of absolute value at most $2^b$ at an unused index $i$. It is allowed only when

$$
 8k\le e_{mi}\le P-s\quad\text{for every sampled }m,
 \qquad e_{mi}\equiv\ell(t_m)-i\bmod P,\quad 1\le e_{mi}\le P .
 \tag{3}
$$

The upper inequality holds at all dictionary indices by the binary estimate of §2. Define

$$
 C=\sum_{i=0}^{P-1}4^i d_i,\qquad
 N_m=\sum_{i=0}^{P-1}4^{P-e_{mi}}d_i,\qquad
 F_m=\frac{t_m^2 N_m}{2^bD}.
$$

**Real estimate.** The original alias error is at most $2(t_m/Q)^2$. Rounding the dictionary costs at most $t_m^2 2^{-b}\sum_{e\ge1}4^{-e}$ since each exponent corresponds to at most one index. The fillers cost at most $t_m^2\sum_{e\ge8k}4^{-e}$. In particular

$$
 |F_m-h(m)|\le 2000 X^{-8}.
 \tag{4}
$$

The real and binary requirements constrain opposite ends of each cyclic interval.

### The missing arithmetic construction

Find allowed coefficients such that

$$
                             D_1\mid C .
 \tag{5}
$$

The test is to perform the completion **before** substituting the sliding variable $m=n+j$. It is an explicit integer constraint. Section 5 explains why the unfilled version already requires excluding every bad terminal.

### Transfer if the completion exists

Write $C=D_1 z$. Choose $r_m\in[s,s+R)$ with $r_m\equiv-\ell(t_m)\bmod R$. Then

$$
 N_m\equiv4^{P-\ell(t_m)}C\equiv4^{r_m}C\bmod D.
$$

Indeed the replacement of an exponent by another congruent modulo $R$ costs a multiple of $D_0$, and $C$ has the complementary factor $D_1$. Thus

$$
 F_m = Z_m^*+G_m,\quad
 Z_m^*=\frac{t_m^2\,4^{r_m}z}{2^b D_0},\quad
 G_m=\frac{t_m^2}{2^b}\frac{N_m-4^{r_m}C}{D}.
$$

The quotient is an integer divisible by $4^s$ since both numerator terms are divisible by $4^s$ and $D$ is odd. Hence $G_m\in2^q\mathbb Z$ with $q=2s-b=70k$.

The sequence $r_m$ has period $R/2=3^{a-1}$, since $t_{m+3^{a-1}}\equiv t_m\bmod3^a$. Its product with a quadratic polynomial gives translate rank at most $3R/2$. More explicitly a shift of $t_m^2 4^{r_m}$ is a linear combination of $1,m,m^2$ times shifted copies of the periodic factor.

Round $z/D_0$ once to the nearest multiple of $2^{-v}$ for $v=2(s+R)+10k$, giving $Z_m$. The additional error is at most $2500 X^{-18}$. The denominator grid has exponent $b'=b+v<5q$. All estimates apply simultaneously to the array of $h$. Subtracting from the constant one gives the array of $f(3m+2)$ at cost of at most one extra unit of rank. Its rank budget is at most $3R/2+1\le N/64$, with total Frobenius residual less than $N^{1/3}/2$ by (4).

## 4. Why these changed parameters suffice

The [two-minor test](../rigidity/hankel-precision.md#1-two-determinant-tests) applies to this rectangular binary array. Set $s'=N/4$, $k'=s'+1$ and $r\le N/64$. Then

$$
 q(k'-r)-b'r\ge q(k'-6r)>qk'/2 .
$$

This exceeds $k'\log_2((k'+N^{1/3}/2)/\sqrt{k'})$. The second determinant bound would require squared residual at least $(3/4)2^{-2/3}N^{2/3}>N^{2/3}/4$ under full rank. Thus the decomposition contradicts full column rank.

For completeness, $B(m)=f(3m+2)$ obeys $B(4t+2)=B(t)$ and $B(3t)=B(4t)$ for $X+N\le t<2X-1$. For the second identity use $12t+2\mapsto6t+1\mapsto9t+2$. In the first identity use two halvings. All states used are within $32X$. A column dependence extends the array on $[X+N,8X)$ to a two-sided recurrence of translate dimension at most $N-1$, as in [the local proof](../rigidity/hankel-windows.md#proof-step-1-extend-any-dependence-to-a-two-sided-recurrence). A single-term relation forces zero throughout that interval. Otherwise the two identities each hold for more than $2(N-1)$ consecutive indices with both arguments in the agreement interval, hence extend everywhere. [The rigidity lemma](../rigidity/hankel-windows.md#proof-step-2-two-substitutions-force-a-constant) makes the sequence constant.

A fixed unit of either colour can be doubled to a number $3m+2$ with $X+N\le m<8X$, since the doublings with that residue occur at ratio four and the admissible interval has ratio greater than four. For a nontrivial cycle choose one unit on the cycle and 1. For escape choose a unit on the escaping path and 1. Their doubled representatives have the corresponding finite colours on all sufficiently late scales, since the paths down by halving stay inside $32X$ and every divergent orbit exits every finite cap. Consequently (5) on unbounded windows for $c_{32X}$ would give **noNontrivialCycle**. The analogous statement for $b_L$ with a cap $L\ge32X$ allowed to vary would give **noDivergentOrbit**.

## 5. What succeeds and what fails

If the sampled terminal deficit is zero on every dictionary index, the zero dictionary and no fillers work. With no fillers this is the only possibility. Distinct odd terminals $y,y'\le25X$ have logarithm indices separated cyclically by more than $s$, since $2^j y\equiv y'\bmod Q$ for $1\le j\le s$ would be equality and hence violate oddness. Also $\ell(y)<P-s$ for every $y>1$ in the dictionary, since otherwise $2^{P-\ell(y)}y\equiv1\bmod Q$ forces impossible equality. The same upper bound holds trivially for $y=1$. A nonzero coefficient has at most $5k+1$ base-four digits, and a marked terminal has a nonzero coefficient because $2^b/(25X)^2>1$. Hence $0<C<D$ in the nonzero case and there are at most $25X(5k+1)$ nonzero digits. A nonzero multiple of $D_1$ below $D$ repeats a nonzero block of $R$ digits $P/R$ times. This requires more nonzero digits than are available.

Even with fillers, (5) is very restrictive. At two observed positions with the same $r_m$, the quantities $Z_m^*/t_m^2$ coincide. Cross multiplication gives

$$
 t_{m'}^2 h(m)-t_m^2 h(m')=0
$$

because it is an integer within $O(X^{-6})$ of a multiple of $2^q$ and has absolute value below $2^q-1$. Each position has another one at the same residue, so the binary deficits must all vanish. This direct obstruction explains why the construction has not yet supplied a weaker sufficient arithmetic input. A useful revision must permit more independent low-period directions or derive the needed cancellation from the positive dynamics itself.

[Exact pole checks](resolvent.json) • [Source code](resolvent.py). The common denominator is real progress on the kernel calculation. Neither the unfilled completion nor an arbitrary deletion of high-period poles gives the missing unbounded upper bound.
