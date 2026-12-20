# Two simultaneous divisibilities of the tilted Syracuse law

**Status.** Paper proofs, unformalized. The elementary bounds in §§1–3 and §5 use no external Diophantine input. Section 4 uses [Evertse, Corollary 1, p. 227](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf#page=4). All statements concern a finite-level rational law. Their use against an escaping integer requires the open [height comparison](height.md).

Write $v_p(0)=+\infty$, and use [the tilted trit functions](trace-rank.md) $\rho_n$ and $D_n=\rho_{n+1}-\rho_n$.

**Theorem.** For every $n\ge0$,

$$
 \min_{y\bmod 3^{n+1}}v_3(D_n(y))=2n .
 \tag{T3}
$$

For each $1<B<3$ and each fixed $K>0$, for all sufficiently large $n$,

$$
 \min_{1\le y\le B^n}v_2(\rho_n(y))\ge 2\lfloor K\sqrt n\rfloor,\qquad
 \min_{1\le y\le B^n}v_2(D_n(y))\ge 2\lfloor K\sqrt n\rfloor.
 \tag{T2}
$$

The quantifier on $K$ uses Evertse. For $B=2$ one can take $K=1/2$ by an elementary inequality alone. At the reflected column $y=-1$ the exact value is $v_2(D_n(-1))=3$ for every $n\ge1$. This distinguishes actual positive columns far below the modulus from arbitrary trit residues.

## 1. Recursion and fibres

Conditioning on the first gap gives

$$
 4\rho_{n+1}(y)-\rho_{n+1}(2y)
   =9\,{\bf1}_{y\equiv2\bmod3}\rho_n((2y-1)/3).
 \tag{1}
$$

This follows by separating the gap $1$ from the remaining geometric series. All operations involving division by $3$ on a residue ring first test divisibility and then decrease the modulus exponent by one. Summing the rational geometric series along finite doubling orbits proves rationality. Projecting the law at depth $n+1$ to depth $n$ drops its last term. Consequently $D_n$ sums to zero on each fibre of reduction modulo $3^n$.

## 2. The trit gain survives the singular denominator

Put $f_m=D_m/9^m$, $Tg(y)=g(2y)$, and $Cg(y)={\bf1}_{y\equiv2\bmod3}g((2y-1)/3)$. The recurrence is

$$
 (4I-T)f_m=Cf_{m-1}\quad (m\ge1).
 \tag{2}
$$

The inverse of $4I-T$ may cost a factor of $3$ on a fibre. We prove that the factor cancels at each depth.

For a $3$-integral fibre-zero function $g$ on $\mathbb Z/3^{m+1}$ let

$$
 \partial g(y)=g(y+3^m)-g(y)\pmod3,\qquad
 \sigma(g)=\sum_{y\bmod3^m}\partial g(y)\ \in\mathbb F_3 .
$$

On three values with sum zero the three cyclic successive differences are equal modulo $3$. Thus $\partial g$ is well-defined on the parent ring. At depth zero $f_0$ on $(0,1,2)$ is $(-1,-2/5,7/5)$, so it is $3$-integral, $\sigma(f_0)=0$, and $f_0$ is nonzero modulo $3$.

Assume these three facts at depth $m-1$. Write $L=2\cdot3^{m-1}$, $A=4^L$, $P=T^L$. Doubling cycles through all units modulo $3^m$ and $2^L=1+c3^m\bmod3^{m+1}$ for $c\ne0\bmod3$. Indeed $v_3(4^{3^j}-1)=j+1$ follows by expanding the cube at each step, giving the stated order. On units $P$ cycles the three children of each parent. Both $f_m$ and $Cf_{m-1}$ are supported on units, and $f_m$ is fibre-zero. Hence $I+P+P^2$ kills $f_m$. Iterating (2) gives

$$
 (A-P)f_m=F,\qquad
 F=\sum_{j=0}^{L-1}4^{L-1-j} T^j Cf_{m-1},\qquad
 f_m=\frac{((A+1)I+P)F}{A^2+A+1}.
 \tag{3}
$$

The denominator has valuation one. Modulo $3$ the numerator is $(P-I)F$. For active $j$ at a unit $y$, replacing $y$ by $2^L y$ increases the child argument $(2^{j+1}y-1)/3$ by $c3^{m-1}$ modulo $3^m$, because $2^{j+1}y\equiv1\bmod3$. As $j$ runs through one period, these active child arguments run through the parent ring modulo $3^{m-1}$ exactly once. Thus $(P-I)F(y)=c\sigma(f_{m-1})=0$ modulo $3$. This proves integrality of $f_m$.

Applying $\partial$ and summing (2) now gives $(4-2)\sigma(f_m)=2\sigma(f_{m-1})=0$ in $\mathbb F_3$. In fact doubling multiplies the child increment by two and permutes the parent ring, and $C$ multiplies the increment by two on the active parents, which map bijectively onto the next parent ring. Finally $C$ sees every argument, so $Cf_{m-1}$ is nonzero modulo $3$. Equation (2) forces $f_m$ to be nonzero modulo $3$. Induction proves (T3).

## 3. A dyadic expansion and an elementary bound

All $\rho_n$ are $2$-integral. In (1), the inverse on each doubling orbit has odd denominator $4^L-1$ for the orbit length $L$. Rearrange (1) at $y/2$, interpreting $2^{-1}$ in the trit ring. Expanding backwards with ratio $4$ gives for every positive integer $q$

$$
 \rho_n(y)\equiv(-9)^n
 \sum_{\substack{j_1,\ldots,j_n\ge0\\J_n<q}}
 4^{J_n}\,{\bf1}_{\displaystyle
 y\equiv\sum_{i=1}^n3^{i-1}2^{J_i}\bmod3^n}
 \pmod {4^q},
 \quad J_i=\sum_{a=1}^i j_a .
 \tag{4}
$$

Indeed at a step with $j$ backwards doublings the child becomes $(2^{-j}y-1)/3$ with coefficient $-9\cdot4^j$. Clearing the cumulative powers of $2$ gives (4).

Take a term of (4) at an integer $y>0$. With $J_0=0$ and $y_0=y$, each $y_i=(y_{i-1}-2^{J_i})/3$ is integral by the congruence. Define $d_i=2y_i+2^{J_i}$. Then

$$
 d_0=2y+1,\qquad
 3d_i=d_{i-1}+2^{J_i}-2^{J_{i-1}} .
 \tag{5}
$$

These are positive integers even if some $y_i$ are negative. Set $i_0=\lceil\log_3(2y+1)\rceil$. Unrolling (5) gives $d_i\le 2^{J_i}$ for $i\ge i_0$, since $3^{-i}d_0\le1$ and the other terms sum to at most $2^{J_i}-1$. Consecutive equal values $J_i=h$ beyond this point permit at most $1+\lfloor h\log_3 2\rfloor$ occurrences, since every further step divides $d_i$ by three. Thus every contributing term satisfies

$$
 n\le i_0+q+\sum_{h=0}^{q-1}\lfloor h\log_3 2\rfloor .
 \tag{6}
$$

If $1\le y\le 2^n$ and $q=\lfloor\sqrt n/2\rfloor$, the right side is at most $(\log_3 2+1/8)n+O(\sqrt n)<n$ for large $n$. Therefore (4) is empty. The same holds at depth $n+1$ with this $q$, proving the elementary case of (T2).

## 4. Fixed blocks remove every fixed square-root constant

We use precisely [J.-H. Evertse (1984), Corollary 1, equations (9)–(12)](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf#page=4). For fixed tuple length and primes $\{2,3\}$, only finitely many primitive, nondegenerate, zero-sum integer tuples $X$ have product of their absolute parts away from $2,3$ at most $\|X\|_\infty^{1/2}$. Primitive means gcd one. Nondegenerate means no nonempty proper subsum vanishes.

After $i_0$, discard the initial consecutive divisions with no increase of $J$. These number at most $q\log_3 2$. Split each increase of $J$ into single units, placing zero divisions between artificial intermediate units. Each unit at current exponent $a$ adds $2^a$ to $d$, followed by $g\ge0$ divisions by three, including all divisions until the next increase. Throughout this rearrangement $0<d\le2^a$ before the increase and $0<d'\le2^{a+1}$ after it. There are fewer than $q$ units.

Fix $L$ independently of $q$. A block of $1\le l\le L$ units starting at exponent $a$ and consuming $G=\sum_{j<l}g_j$ divisions satisfies

$$
 d+\sum_{j=0}^{l-1}2^{a+j}3^{u_j}-3^G d'=0,
 \qquad u_j=\sum_{k<j}g_k,\qquad 1\le d,d'\le 2^q .
 \tag{7}
$$

All but the last term are positive. Dividing by the common gcd makes this a primitive nondegenerate tuple. The gcd is at most $2^q$ because of the term $2^a$. The product away from $2,3$ is at most $2^{2q}$, and the maximum absolute coordinate is at least $3^G/2^q$. If $G\ge4q$, this maximum exceeds $2^{4q}$ and tends to infinity. Evertse's finite exceptional set for the finitely many lengths $l\le L$ rules this out once $q$ is sufficiently large depending on $L$.

Partitioning successively into blocks of $L$ units and a final short block now gives

$$
 n-i_0\le q\log_3 2+4q\lceil q/L\rceil .
$$

Taking $q\to\infty$ first and then $L\to\infty$ shows that the positive part of $n-i_0$ is uniformly $o(q^2)$ whenever a term contributes. For $q=\lfloor K\sqrt n\rfloor$ and $y\le B^n$ with $B<3$, we instead have $n-i_0\ge (1-\log_3 B)n-O(1)$. This is a contradiction. Formula (4) at depths $n,n+1$ proves (T2). $\square$

**Scope.** There is no uniform height bound in a growing number of summands here. We first fix the block length. This argument does not produce a computable onset for arbitrary $K$, a linear valuation bound, or any upper bound on the denominator away from $2,3$. The [ATG literature audit](sources.md) explains why replacing Evertse by a general effective radical inequality requires checking exceptional loci.

## 5. Controls and actual matrix entries

For $y=-1$ and $q=2$, the only contributing sequence in (4) has every $J_i=1$. The all-zero sequence gives $(3^n-1)/2$ and a delay of $s>0$ zeros before switching to one subtracts $(3^s-1)/2$ from $3^n-1$. Thus $\rho_n(-1)\equiv 4(-9)^n\bmod16$ and $D_n(-1)\equiv8\bmod16$ for $n\ge1$.

On odd $1\le y\le 2^n$ the physical row entries $D_{n+i}(y)/y^2$ inherit both lower bounds, since $y$ is a dyadic unit and columns divisible by $3$ vanish for $n\ge1$. In particular these rows carry the divisibilities required in [the determinant test](height.md). They also carry denominators at many other places. The [finite checks](check.py) verify (1)–(4), the two valuation patterns and the reflected control on small rings. They do not prove an asymptotic bound.
