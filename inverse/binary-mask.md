# A binary upper mask at a freely chosen rank

**Paper construction.** For $X=2^k$, $N=X/32$, $k\ge10$, $L\ge3X$, let $P(x)$ be survival through the first $k$ shortcuts and let $P$ also denote its overlapping matrix. At each integer $1\le m\le k-5$ there is a binary matrix $U$ with

$$
 P\le U\le 1,\qquad
 \operatorname{rank} U\le3\cdot2^m,\qquad
 \frac{\|U-P\|_F^2}{XN}\ll
 \frac{(1+h)2^{-\lambda h}}{(1+m)^{3/2}}2^{-\delta m},
 \tag{1}
$$

where $h=\log_2(L/X)$, $a=\log_3 2$, $\delta=1-H_2(a)=0.05004447\ldots$, $\lambda=\log_2(a/(1-a))/\log_2 3>0$ and $H_2$ is binary entropy. The matrix uses only first-exit computations through time $m$. In particular it has vanishing relative error for **any** growing rank allowance, even at $L=3X$. The true stay bit has a further cost from late exits. There is no estimate here forcing that cost to vanish.

The idea is to retain only those copied exits that are valid on an entire interval of a parity class. This preserves disjointness when copying different masks at different strides. A first-passage bound saves an extra factor $(1+m)^{-3/2}$ in squared error. The [survivor-only test](active-relative.md) explains why one-sidedness is useful even for an approximation with huge correcting terms.

[Original layer estimate](../research/layers.md) · [Late test checked in Lean](../research/late.md) · [Exact checks](binary_mask.py) · [Data](binary_mask.json) · [Handoff](handoffs/binary-mask.json)

## 1. Counting all low residues that can first exit

Let $M_t(x)$ indicate first exit at time $t$. For $1\le t\le k$ let $p_t$ be the fraction of residues modulo $2^t$ for which **some** $x$ in the address window $[X,2X+N-2]$ satisfies $M_t(x)=1$. Then

$$
 p_t\ll (1+h)2^{-\lambda h} (1+t)^{-3/2}2^{-\delta t}.
 \tag{2}
$$

Use $\gamma=\log_2 3$, $s_i$ the odd count through $i$ departures and $S_i=\gamma s_i-i$. By parity lifting, the paths $(S_i)_{i\le t}$ under uniform input residues modulo $2^t$ are exactly the fair binary walk. For any start realizing first exit at $t$,

$$
 S_i\le h\quad (0\le i<t),\qquad h-2<S_t<h+1 .
$$

Indeed $T^i x\ge x2^{S_i}$ and each jump in $S$ is below one. On the final step $T^t x\le x2^{S_t}+(3/2)^t$, with $x<(2+1/32)X$, $(3/2)^t\le X$ and $L\ge3X$. The lower endpoint follows since $(L-X)/((2+1/32)X)>2^{h-2}$.

Change the probability of an odd step to $a=1/\gamma$. This makes the walk centred. The ratio of the original word probability to the new one equals

$$
 \frac{2^{-t}}{a^{s_t}(1-a)^{t-s_t}}
 =2^{-\delta t-\lambda S_t}
 \ll 2^{-\delta t-\lambda h}
$$

on the indicated paths. This is the same entropy tilt as in the [prefix estimates](../research/layers.md#3-mask-cost-without-a-synchronization-assumption), now with the first crossing retained.

### Three factors of the square root

For a mean-zero walk with independent identically distributed increments bounded in absolute value by one and variance $\sigma^2>0$, the chance of staying at most $z\ge0$ up to step $n$ is $O_\sigma((1+z)/\sqrt n)$. To see this, stop on leaving $[-\sqrt n,z]$ or at time $n$, whichever comes first. The stopped value $V$ has mean zero and lies between $-\sqrt n-1$ and $z+1$. Thus the lower exit probability is at most $(z+1)/(\sqrt n+z+1)$, and $\mathbb E V^2\le(\sqrt n+1)(z+1)$ by expanding $(V+\sqrt n+1)(z+1-V)\ge0$. The stopped second moment equals the variance times the expected stopped time. Markov's inequality bounds the probability of reaching time $n$ without exiting. The two events give the claim.

Split the tilted path into three consecutive pieces of comparable lengths, absorbing $t<6$ into the constant.

1. The first piece stays below $h$, with probability $O((1+h)/\sqrt t)$.
2. Reading the final piece backwards, its successive sums $S_t-S_{t-i}$ exceed $-2$. Apply the preceding estimate to the negatives of these increments for cost $O(1/\sqrt t)$.
3. Given the two outer pieces, the middle sum must land in an interval of length three. The maximum mass of a binomial law with parameter $a$ and length comparable to $t$ is $O_a(1/\sqrt t)$, by evaluating the mode with Stirling's bound. Only a bounded number of counts fit.

The first and last conditions involve disjoint increments. Multiplying the three bounds and restoring the likelihood ratio proves (2). The factor of $1/t$ beyond a single binomial atom uses both ends of first passage. Neither later returns nor maxima of untested trajectories were estimated.

## 2. Keep a whole interval or none of it

For $1\le t\le m$ set

$$
 r_t=2^{\lfloor(m+t)/2\rfloor},\qquad w_t=N/r_t,\qquad
 j_t=j-2^t\big(\lfloor j/2^t\rfloor\bmod w_t\big).
$$

Then $2^t w_t\mid N$. For the position $(n,j)$ put

$$
 x^-_t=n+j_t,\qquad x^+_t=x^-_t+2^t(w_t-1),\qquad
 C_t(n,j)=M_t(x^-_t)M_t(x^+_t),\qquad U=\mathbf1-\sum_{t=1}^m C_t .
$$

The two endpoints are addresses of the original window. Every iterate through time $t$ is increasing affine on a fixed low-$t$ residue class. On that class, the set where the first exit is at $t$ is an interval, from intersecting all earlier upper bounds and the last strict lower bound. Therefore $C_t(n,j)\le M_t(n+j)$, as the actual address lies between the endpoints on the same class. In particular the $C_t$ never overlap at one cell. This gives $P\le U\le1$ and integrality.

There are only $r_t$ distinct offsets $j_t$, giving at most $r_t$ different columns of $C_t$. The geometric sum $1+\sum_{t\le m}r_t\le3\cdot2^m$ proves the rank bound. Computing the first exits through $m$ on the window takes $O(Xm)$ word operations and $O(X)$ words, with no need to materialize the matrix.

For one column and one active residue at time $t$, at most $2(w_t-1)$ addresses of the actual interval fall within $w_t-1$ quotient steps of either endpoint where a false omission could occur. Hence the exact count gives

$$
 \frac{\|U-P\|_F^2}{XN}
 \le \sum_{t=1}^m\frac{2(w_t-1)2^t}{X}p_t
       +\sum_{t=m+1}^k p_t .
 \tag{3}
$$

The second term uses complete residue periods in each column. There are no cross terms by disjointness. For the first sum use $2 w_t 2^t/X=2^{-\lfloor(m-t)/2\rfloor}/16$. Inserting (2), the terms $t\ge m/2$ sum to the claimed order by $\delta<1/2$. Earlier terms gain an additional geometric factor in $m$, absorbing the polynomial. This proves (1).

## 3. A simultaneous upper bound on the actual table

Let $f=b_L$ or $c_L$, let $e$ be the corresponding exit bit, and $g(x)=f(T^k x)$. Then exactly

$$
 H_X(f)=e\mathbf1+P\odot(H_X(g)-e\mathbf1),
$$

where $\odot$ denotes the entrywise product. Suppose $H_X(g)=Z+G+E$ is any candidate with $\operatorname{rank}Z\le r$, $2^b Z$ integral and $G$ divisible by $2^q$. Then use

$$
 Z'=e\mathbf1+U\odot(Z-e\mathbf1),\qquad
 G'=U\odot G .
$$

The original grid and precision remain valid and

$$
 \operatorname{rank} Z'\le 1+3\cdot2^m(r+1),\qquad
 \frac{\|H_X(f)-Z'-G'\|_F}{\sqrt{XN}}
 \le\frac{\|E\|_F}{\sqrt{XN}}+
 O\left((1+h)^{1/2}2^{-\lambda h/2}(1+m)^{-3/4}2^{-\delta m/2}\right).
 \tag{4}
$$

Rank follows by expanding entrywise products of rank-one matrices. The residual is $U\odot E+(P-U)\odot(H_X(g)-e\mathbf1)$, which proves the bound even when the separate terms $Z,G$ have enormous heights. A mask taking values larger than one would lose control of the first term. In particular $Z'=U$ approximates the stay table up to the displayed mask term plus the square root of the true late-exit mass weighted by the Hankel entries. With $m=k-11$ the mask alone has rank below $N/16$ and relative norm error $O(X^{-\delta/2}k^{-3/4})$ uniformly over the caps.

More generally if the resulting error in (4) is $o(1)$ **in the normalization there**, the original table has a free relative fit. The [surviving-position criterion](active-relative.md) reads a stronger implication directly from the product form when the rank of $Z$ is small. On a surviving entry the mask $U$ is exactly one, so the original problem there sees $Z$ itself. This testing rank can be far smaller than the rank of $Z'$.

A [variable-width layer construction](variable-layers.md) gives the sharper rank budget when copying actual delayed labels. The term $E$ or its surviving restriction remains the principal obstacle. A close fit to $P$ alone cannot certify late behavior. A first visit to an artificial bad terminal after $k$ steps would change that behavior while leaving the prefix unchanged.

## 4. Replay and context

Run `python -B inverse/binary_mask.py --check` for the [exact record](binary_mask.json). The implementation checks interval containment before counting the cost. It computes the active residues and the bound (3) as exact rational numbers and verifies the first-passage restrictions by powers of integers. The signed and shifted variants change the underlying affine intercepts. Their successes or failures are diagnostic only. The sharp exponent in (2) is proved here for $3x+1$.

Mali's local query “Collatz maximal excursion stopping time parity prefix exit masks” returned [Terras (1976)](https://doi.org/10.4064/aa-30-3-241-252) among the relevant references on stopping time. The construction above uses the parity observations and the explicit threshold count, with no extrapolation from statistical stopping time to a fixed orbit. The proof of (2) is a direct first-passage estimate. No priority claim is made.
