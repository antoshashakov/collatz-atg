# A relative error test after accounting for all first exits

**Checked in Lean.** [Counting proof](../lean/ATG/SlopeStop.lean) · [Official implication](../lean/ATG/LateStay.lean) · [Layered approximation](layers.md) · [Exact test](../checks/late.py) · [Data](../evidence/late.json) · [Handoff](handoffs/late.json)

Put $X=2^k$, $N=X/32$ for $k\ge5$ and take a single finite $L\ge3X$. With the shortcut $T$ let $\tau_L(x)$ be the first index with $T^i x>L$, or infinity. Define $b_L(x)=\mathbf1_{\tau_L(x)=\infty}$ and $P_{k,L}(x)=\mathbf1_{\tau_L(x)>k}$. Then

$$
 \boxed{\quad
 \liminf_{k\to\infty}\inf_{L\ge3X}
 \frac{\|H_X(b_L)-H_X(P_{k,L})\|_F^2}{XN}=0
 \quad\Longrightarrow\quad \text{noDivergentOrbit}. \quad} \tag{1}
$$

This permits $L=3X$ throughout. The numerator counts exactly those addresses with $k<\tau_L(x)<\infty$, **including their Hankel multiplicities**. The Lean formulation uses arbitrary positive real tolerances and lower bounds on $k$, so it does not assume the infimum is attained. Every individual test is finite. The converse with freely chosen caps is elementary since a finite set of bounded starts has a common bound.

The baseline now includes the large early-exit term that prevents using the all-ones criterion at linear caps. Nothing here requires a conjecture about almost all trajectories. The open step is to bound the late count. In particular, evaluating the first $k$ iterates does not decide that count.

## 1. Why the premise suffices

Assume an unbounded positive orbit. The formal Mazur predecessor result gives $\delta>0$ such that for every large $Y$, at least $\delta Y$ positive starts through $Y$ are unbounded. Take a fixed $B=2^s>2/\delta$ and put $Y=2^{k-s}$, $d=k-s$.

For those smaller starts, at most $Y/B$ leave the box by time $d$. Here are the finite details behind [early_bound](../lean/ATG/SlopeStop.lean). Write $m_i(x)=3^{a_i(x)}$, where $a_i$ counts odd departures. One has

$$
 T^i(x+2^i z)=T^i x + m_i(x)z,\qquad
 2^i T^i x\le m_i(x)x+(2^i)^2 .
$$

The first formula and $m_i(x+2^i z)=m_i(x)$ follow together by induction. The second follows by the shortcut rule. The inputs $x,x+2^i$ at depth $i$ have the same $m_i$ and opposite next parities. Define $W_i(x)$ to be $B2^i$ if $m_j(x)\ge B2^j$ at any $j\le i$, and $m_i(x)$ otherwise. Thus

$$
 W_{i+1}(x)+W_{i+1}(x+2^i)\le 4W_i(x),\qquad
 \sum_{x=1}^{2^d} W_d(x)\le (2^d)^2 .
$$

After a threshold crossing this just uses the cap on each summand. Without a crossing the two unclipped multipliers are 1 and 3. As $L\ge(B+1)Y$, each early exit costs $BY$ in this sum. The proof uses the actual low words.

At least $\delta Y/2$ unbounded starts $y\le Y$ survive $d$ steps. Double each of them until it first lies in $[X,2X)$. This takes at least $s$ doublings. Every inserted step is internal, so the lifted address survives **all $k=d+s$ steps** and still exits later. This gives a positive proportion of late addresses. One justification is to drop the starts below $\delta Y/4$, after which the number of doublings is bounded in terms of $\delta$ and $B$. Trimming a small left margin of the octave then leaves a positive fraction of the $XN$ cells.

The Lean proof uses [the sharper discrete count](../lean/ATG/RelativeError.lean). Pull the late indicator back to all smaller starts by asking whether some doubling in $[X,2X)$ is late. That bit is exactly invariant under doubling below $X$ and has no additional failures on the window. It would have failure proportion at least $\delta/(2B)$ on the prefix through $X$. The earlier count bounds the proportion by $3/K$ whenever $K\ge32$, $X\ge K^2$ and the normalized window error is at most $1/(4K^4)$. Take $K>6B/\delta$. This proves (1).

## 2. An actual integral approximation

The [mask calculation, §3](layers.md#3-mask-cost-without-a-synchronization-assumption) supplies the explicit matrix $Z^{\rm pre}_{n,j}=1-\sum_{t=1}^d M_t(n+j_t)$, where **here** $d=\max(0,k-13)$ is the number of retained masks. It has rank at most $N/16$, denominator exponent zero and no divisible error, at every precision. For $\gamma=1-H_2(\log_3 2)$,

$$
 \left|\|H_X(b_L)-Z^{\rm pre}\|_F-
          \|H_X(b_L)-H_X(P_{k,L})\|_F\right|
       \le O(N^{1-\gamma/2}). \tag{2}
$$

Thus an $o(N)$ norm bound for **this** integral approximation also suffices. This is a paper consequence of the formal criterion and the deterministic mask bound. The formula (2) does not promise that size for the actual residual. The approximant itself uses $O(Xk)$ address arithmetic and no terminal label queries. At fixed linear cap even full rank of the actual stay matrix is compatible with a positive solution to (1).

## 3. A power saving on a longer, finite interval of clocks

Let $a=1-\tfrac12\log_2 3$, $b=\log_2(3/2)$. Uniformly in $L\ge3X$ the following holds with a constant $\xi=\xi(c)>0$,

$$
 \frac{\#\{(n,j): k<\tau_L(n+j)\le c k\}}{XN}
     =O_c(X^{-\xi}). \tag{3}
$$

* **Elementary range** $1<c<1+a/b=1.35475\ldots$. At step $k$ the odd count exceeds $(1/2+\epsilon)k$ on only an exponentially small fraction by the parity bijection on each full column and a binomial tail bound. Otherwise $T^k x+1\ll X^{1-a+\epsilon\log_2 3}$. There are at most $(c-1)k$ further steps, each multiplying state plus one by at most $3/2$. Choose $\epsilon$ sufficiently small. No new exit is possible in that interval.
* **Extended elementary range** $1<c<1/a+1/b=6.52835\ldots$. The first version used an outside first-entrance theorem. The finite-clock count in [the cut calculation, §2](../rigidity/cut-flow.md#2-polynomial-cost-of-stopping-short) removes this assumption. This uses an idea from [the uniform first-entrance manuscript, §3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72). The full first-entrance theorem and the stronger [clock and landing estimates](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-960dbcb247) concern uniform bounds in much wider parameter ranges. This proof only needs $O_c(k)$ steps and a cutoff which is a fixed power of $X$.

**Proof for the second range.** It suffices to count on both full octaves $[X,2X)$ and $[2X,4X)$, since each address appears at most $N$ times. Fix small $\beta,\epsilon>0$ so that

$$
 c< \frac{1-\beta}{a+\epsilon}+\frac{1-\beta}{b}.
$$

In this proof $\epsilon$ is the tolerance in log growth, independent of the manuscript exponent. Let $H=2^{\lfloor\beta k\rfloor}$. Choose $\lambda>0$ much smaller than $\beta$ and use dyadic levels $2^k,2^{k-\lfloor\lambda k\rfloor},\ldots$ down to $H$. In the first block start from the original input, with level parameter $R=2^k$. For the other blocks start at the first visit to $(R/2,R]$ after descending from above $R$. The last drop may be shorter. The number of blocks is bounded independently of $k$.

At a level $R$ use the next $m=\lfloor(\log_2 R)/2\rfloor$ steps. Except on a set of size $O(R^{1-\kappa})$ the logarithmic slope $D_i=\log_2(3^{s_i}/2^i)$ satisfies

$$
 |D_i+a i|\le (\epsilon/4)i+\zeta k \qquad(0\le i\le m)
$$

for an arbitrarily small fixed $\zeta>0$. This follows by the parity bijection, exponential binomial tails and the union bound, with the incomplete starting interval enlarged to a whole period multiple. The first block is counted directly.

For any later block count only the first failing block. All earlier successful blocks take at most $C k$ steps in total for a fixed $C$. For a particular first landing $y\in(R/2,R]$ at time $t\le Ck$ write $a'$ for the number of odd inputs to that time. Then

$
 x\le \frac{2^t y}{3^{a'}}=
 x\prod_{\substack{0\le i<t\\T^i x\ {\rm odd}}}\left(1+\frac1{3T^i x}\right)
 \le x\exp(Ck/(3R)).
$

Since $X\le x<4X$ and $R\ge H$, only a bounded number of $a'$ are possible at fixed $y,t$. For each such count at most $O(1+kX/R)$ integers $x$ fit into this interval. Summing over $t$, each bad landing costs $O(k^2 X/R)$ original starts. Thus the failing fraction is $O(k^2 R^{-\kappa})$, a power saving even after summing over the levels. This argument uses the entire path to the bad site. There is no resampling of the low bits there. Taking $\epsilon<a/2$, $\lambda<a\beta/8$ and then $\zeta$ small enough, every block meeting its test reaches the next level within $m$ steps. Indeed the multiplicative part at $m$ is at most $4R\,2^{-(a-\epsilon/4)m+\zeta k}$ and the additive part is below $(3/2)^m$.

All blocks after the first start below $X\,2^{-\lfloor\lambda k\rfloor}$. The slope bound and the same additive bound prevent an exit during these blocks when $\zeta<\lambda/2$. The first block ends before $k$. The total time to $H$ is at least $(1-\beta)k/(a+\epsilon)-O(1)$, since a completed block of length $i$ can lose at most $(a+\epsilon/4)i+\zeta k$ bits of log size. Here use nonnegativity of the additive term and choose $\zeta$ small enough in terms of the fixed number of blocks to absorb the sum of tolerances. From any positive value below or at $H$, an exit requires at least $(1-\beta)k/b-O(1)$ further steps by the elementary maximum growth bound. This proves (3).

In particular one can replace the late term of (1) by the mass of first exits **after $6k$**. Equivalently, the explicit rank-$N/16$ prefix approximant is polynomially accurate for the entire survival test through $6k$ shortcuts. No estimate on a trajectory first exiting after that deadline follows from this proof.

## 4. Exact checks and limitations

Run `python checks/late.py --check`. Counts at $X=2^{18}$, $XN=2,147,483,648$ are shown with multiplicity. “After” means the first exit is finite and strictly later than the indicated time. The artificial terminal treats first arrival at 5 as an exit.

| Map and cap | By $k$ | After $k$ | After $4k$ | After $6k$ |
|---|---:|---:|---:|---:|
| $+1$, $3X$ | 820,017,931 | 55,963,086 | 122,880 | 0 |
| $+1$, $64X$ | 14,435,989 | 25,447,102 | 919,722 | 79,168 |
| $+1$ with terminal 5, $3X$ | 820,099,851 | 1,245,239,406 | 605,300,629 | 201,118,992 |
| $-1$, $3X$ | 819,890,701 | 61,211,702 | 8,192 | 0 |
| $+5$, $3X$ | 820,302,248 | 65,961,800 | 196,608 | 0 |

Raising the cap can move an exit from early to late. Even the last two rows can have zero observed late mass at some deadlines while admitting nontrivial cycles, because this test concerns **boundedness**. A planted terminal violates the shortcut rule at 5 and is outside the proof of (3). At $X=1024$ the checker also computes all matrix entries directly. The 40 smaller-scale checks on the genuine map verify the early counting inequality and the doubling transfer at $s=1,2,4,6$.

**Next decisive estimate.** At $L=3X$ or other chosen caps, prove a vanishing upper bound on the fraction of genuine addresses whose first exit is finite but occurs beyond the controlled time window. Bounds for the number of distinct states reached by that window lose the multiplicities of their inverse trees. Fixed positive mass could pass through one small origin and then follow the same path to the cap.
