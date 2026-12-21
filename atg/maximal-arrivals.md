# A finite weighted version of the canonical winner test

**Paper upper for boundedness.** The unrestricted gain comparison and canonical escape origin are [n-b11471413a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b11471413a), including the empty arrival and the tie rule. See also [n-43028b250a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-43028b250a), [n-8c6b8b9769](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8c6b8b9769) and [n-9e5f88eb87](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e5f88eb87). We apply that principle to actual first exits, with origin weights, path discounts and a sum of peak probabilities. Only paths through the cap are compared here. There is no growth estimate on the winning cutoff yet.

## 1. One optimization on the exit forest

Use $T(x)=x/2$ for even $x$ and $(3x+1)/2$ otherwise. Write $a(x)=3^{x\bmod2}/2$, $A_j(x)=\prod_{i<j}a(T^i x)$. At an integer cap $L$, stop each start $x\le L$ on its first departure to $F_L(x)>L$, at time $\tau_L(x)$, ignoring nonexiting starts. The graph is a forest oriented towards the exit values.

For a positive starting weight $K(x)$ and a positive divisor $D(x)$ on departures, put
$$
 R_j(x)=\prod_{i<j}\frac{a(T^ix)}{D(T^ix)},\qquad
 V(y)=\max\left(\{K(y):y\le L\}\cup
     \left\{\frac{a(z)}{D(z)}V(z):z\le L,\ Tz=y\right\}\right).
                                                               \tag{1}
$$
Use (1) at vertices on exiting paths, including the exit values. Process a vertex after its predecessors. Store also the winning start and length, choosing **shorter**, then **smaller starting integer**, in a tie. For unweighted gains equality already forces equal length by prime factorization. The number of rational comparisons and multiplication steps is $O(L)$ for rational weights with variable bit lengths, excluding evaluation of the weights.

For each exit $F$ denote its winner by $b(F)$ and put $d=\tau_L(b(F))$. Then simultaneously for $0\le j\le d$, setting $b=b(F)$,
$$
  V(T^j b)=K(b)R_j(b),\qquad
  K(b)R_j(b)>K(T^j b)\quad(0<j<d).                               \tag{2}
$$
Indeed any better arrival to $T^j b$ can be followed by the same suffix. The multiplier is positive and the length and origin tie rules are preserved. An interior repetition would prevent an exit. The strict inequality uses the zero-length competitor. This compares all arrival dates available within the forest, including dates larger than $j$. For $K=D=1$, $A_j(b)>1$ through the final date as well, since the last departure is odd.

## 2. The error estimate

Suppose the weights satisfy, uniformly in $L$,
$$
 k_1x^\eta\le K(x)\le k_2x^\eta \quad(0\le\eta<1),\qquad
 1\le\prod_{i<j}D(T^ix)\le k_3
$$
on exiting paths through the cap, for fixed positive constants. For example use $K=D=1$, or a bounded positive factor multiplying $x^\eta$. The [simple path packing estimate](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path) permits $D(x)=1+c/x$ for fixed $c\ge0$. See [the critical-origin estimates](../inverse/critical-origin.md) for such path discounts.

For any start $x$ exiting at $F$,
$$
 b(F)\ll x.                                                    \tag{3}
$$
In fact with $W_j(x)$ the product of $3z/(3z+1)$ on the odd departures and $F=T^j x$, we have $A_j(x)=F W_j(x)/x$. The packing estimate gives $W_j(x)\ge c_0>0$. The winning value is at most $k_2 F b(F)^{\eta-1}$ and the competitor gives at least $c_0 k_1 F x^{\eta-1}/k_3$. This proves (3).

Take $X=2^k$, $N=X/32$, $L\ge X^2$, $k$ sufficiently large. Sample $x=n+j$ uniformly over the overlapping cells $X\le n<2X,\ 0\le j<N$. Let $\beta=0.0691$ using the same mixed Fourier input as in [the record-cap estimate](../research/record-cap.md#3-discarding-the-larger-origins), or $\beta=0.05$ with its elementary input. For a subset $\mathcal E$ of exit values let $H$ be any positive lower bound for $b(F)$ on that subset. Then
$$
 \boxed{\quad
 \Pr(F_L(x)\in\mathcal E)
     +\sqrt k\sum_{F\in\mathcal E}\max_d
          \Pr(F_L(x)=F,\ \tau_L(x)=d)\ll H^{-\beta}.
 \quad}                                                        \tag{4}
$$
Every event in (4) requires a finite exit. Apply (3) at the odd split $a$ from [the last maximum on the actual cell trajectory](../research/record-cap.md#2-splitting-one-actual-trajectory). It reaches the same $F$ without an earlier exit. Hence $a\gg H$. The sums over these large splits in that proof give (4), including the square root on the specified-date part.

For all exits put $B_L=\min_F b(F)$, with $B_L=L+1$ if there are none. For the actual Hankel matrix of the no-exit bit and the integral matrix of ones $\mathbf J$,
$$
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}\ll B_L^{-\beta}.           \tag{5}
$$
The approximant has rank one, zero denominator exponent and zero divisible error. One may also choose the weight system giving the **largest winning integer** separately for each exit, provided the constants in (3) are common. Indeed each path reaches just one exit.

If $B_L$ tends to infinity on one cofinal high-cap sequence, (5) and the [checked rank-one criterion](../lean/ATG/OnesError.lean) imply boundedness. Conversely an unbounded trajectory from $x_0$ forces $B_L\ll x_0$ for every $L\ge x_0$. This is why the weight choice alone cannot settle the question. The proof requires a separate obstruction to all small winners.

## 3. Prefix exclusions and exact controls

Here are three elementary screens for $K=D=1$.

* An origin $b\equiv2\bmod3$ loses at its own vertex to $(2b-1)/3$, an odd predecessor with gain $3/2$.
* An origin $b\equiv4\bmod9$ with $2b\le L$ loses to $(8b-5)/9$. Its three departures visit $(4b-1)/3,2b,b$, giving gain $9/8$.
* Put $r=v_2(b+1)$ and $b=2^r v-1$. If the path runs through the first $r+2$ departures, $3^r v\equiv1\bmod4$ is excluded by [the known shorter path](phase-packets.md#6-a-compulsory-extra-branch-beyond-the-all-odd-limit). The shorter arm stays below the cap through the internal dates since its ascent ends at $3^{r-1}v-1$ and is followed by a halving. In particular this applies when $b\le\sqrt L$ and $L\ge4096$. The first $r$ departures reach $3^rv-1\le (b+1)^{\log_2 3}-1$, below $L$, and are followed by a halving. The earlier strict prefix condition also gives $r\ge2$ in this range.

Run `python -B atg/maximal_arrivals.py --check`. The [verifier](maximal_arrivals.py) compares (1) with the literal maximum over all paths obtained by simulating every positive start. It uses pure gains, weight 4 on units and 1 on nonunits, and a divisor $D(x)=1+1/x$ on every departure. In [the data](maximal-arrivals.json) at $L=4096$ there are 683 exit values. The unit weight changes 127 winners and moves the least one from 27 to 31. The tested divisor alone changes none. These are checks of selection, with no claim of an improved asymptotic constant: the comparison factor in (3) depends on the weights. The first-switch checks under changes to the positive law are in [the companion verifier](phase_packets.py). See the [handoff](handoffs/maximal-arrivals.json).

Mali's local searches included “inverse Collatz greedy minimal 3-adic predecessor clock” and “Collatz first halving 3x+2 predecessor (x−1)/2”. The principal prior references above are the campaign's explicit canonical-winner reports.
