# A parity test using every positive lift

**Boundedness only, paper proof.** The [positive harmonic trace](../inverse/harmonic-trace.md) has a signed analogue at frequency $1/2$. It captures the imbalance between odd and even visits on **any one** hypothetical escaping path. The estimate that would rule out this imbalance remains open.

[Exact replay](checks/alternating_trace.py) · [Data](evidence/alternating_trace.json) · [Handoff](handoffs/alternating-trace.json)

## 1. The signed test and its open upper bound

For positive odd $x$ write $e(x)=v_2(3x+1)$, $Ux=(3x+1)/2^{e(x)}$, $w(x)=3x/(3x+1)$ and $W_i(x)=\prod_{d<i}w(U^d x)$. Let $\gamma=\log_2 3$. Use the fair geometric cylinder density
$$
 \rho_0(y)=1,\qquad
 \rho_{n+1}(y)=\sum_{e\ge1,\ 3\mid2^ey-1}
       (3/2^e)\rho_n((2^ey-1)/3).
$$
Thus $\rho_n$ is defined at **all** positive integers and is periodic modulo $3^n$. Consider
$$
 P_n=\sum_{y\ge1}(-1)^{y+1}\frac{\rho_n(y)}{y},\qquad
 I_n=\sum_{y>0\ {\rm odd}}\frac{\rho_n(y)-1}{y},\qquad
 \delta=\lim_n I_n/n .
$$
Both series are taken in increasing order. The alternating coefficient of $P_n$ has mean zero by the odd ternary period. By the [balance identity](../inverse/harmonic-trace.md#5-a-one-period-formulation-and-an-exact-balance), $\delta=\frac12\ln(4/3)-K\ge0$ with $K=\lim_n\sum_{y>0\ {\rm odd}}\rho_n(y)/(y(3y+1))$. The paper inputs of that argument imply $\delta=0$ exactly when all positive orbits are bounded.

For **any** integers $N\to\infty$, $1\le L\le N$ with $L\to\infty$, set
$$
 \mathcal P(N,L)=\frac1L\sum_{N\le n<N+L}P_n/n.
$$
Then
$$
 \boxed{\quad
 (2-\gamma)\delta\ \le\ \liminf\mathcal P(N,L)
 \ \le\ \limsup\mathcal P(N,L)\ \le\ \delta .\quad} \tag{1}
$$
Thus an upper bound $\mathcal P(N,L)\le o(1)$ along **one** such choice implies `noDivergentOrbit`. It suffices to replace $P_n$ by its first $3^n$ terms. For each residue the omitted tail is alternating with decreasing magnitudes, so the total absolute error after summing over residues is at most $3^{-n}\sum_{y=1}^{3^n}\rho_n(y)=1$. The ordinary forward comparison to the [formal late-stay test](../lean/ATG/LateStay.lean) goes through (2) of the positive harmonic trace. No new Lean theorem is claimed here.

One may also use the first-period parity test with $\rho_n-1$ throughout, as the subtracted term is bounded by one. A large value of a single row is insufficient to contradict the test. The short average in (1) is used to control possibly very large gaps at neighboring dates.

## 2. Every positive extension and a summable signed source

Write $a_n(y)=\rho_n(y)/y$, $D_n=a_{n+1}-a_n$, $q_n=3^{n+1}$. For a measure $v$ on positive odds define
$$
 Fv=\sum_{x\ {\rm odd}} w(x)v(x)\delta_{Ux},\qquad
 Bv=\sum_{x\ {\rm odd}}w(x)v(x)
                \sum_{0\le r<e(x)}\delta_{2^r Ux}.
$$
Here $\delta_z$ is unit mass at $z$. The restriction of $B$ to odd outputs is $F$. At every positive output,
$$
 a_{n+1}=B(a_n|_{\rm odd}),\qquad D_{n+1}=B(D_n|_{\rm odd}). \tag{2}
$$
Indeed an inverse branch with exponent $b$ gives the positive odd integer $x=(2^b y-1)/3$ and weight $(3/2^b)/y=w(x)/x$. Conversely, for each $x$, the valid $y$ are exactly $2^r Ux$, $0\le r<e(x)$, with $b=e(x)-r$. The charge of this entire list against $(-1)^{y+1}$ is $2-e(x)$. Keeping only odd outputs would replace this factor by 1.

Here and below the input estimate is [Tao, Proposition 1.14](https://arxiv.org/pdf/1909.03562v7#page=11) in the form
$$
 q_n^{-1}\sum_{y=1}^{q_n}|\rho_{n+1}(y)-\rho_n(y)|
        \ll_A(1+n)^{-A}\qquad(A>0).
 \tag{3}
$$
We adapt the signed-source proof of [n-1ec045a3e0, (4)–(5)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1ec045a3e0) to the discounted transition, including **even** outputs in the error. Put
$$
 C_n=D_n\mathbf1_{y\le q_n},\qquad
 t_n=D_n\mathbf1_{y>q_n,\ y\ {\rm odd}},\qquad c_n=C_n|_{\rm odd}.
$$
Since $2^rUx\le(3x+1)/2\le3q_n$ when $x\le q_n$, (2) gives
$$
 C_{n+1}=B c_n+v_{n+1},\qquad
 v_{n+1}=\mathbf1_{y\le q_{n+1}} B t_n .
$$
For $u_0=c_0$, $u_j=v_j|_{\rm odd}$ at $j\ge1$,
$$
 c_n=\sum_{0\le j\le n}F^{n-j}u_j,\qquad
 \sum_{j\ge1}(1+j)^A\|v_j\|_1<\infty\quad(A>0). \tag{4}
$$
To check the second assertion, split $q_n<x\le 2^{2n}q_n$ into octaves. The absolute sum of $t_n$ per octave is $O_D((1+n)^{-D})$ by (3). There are $2n$ octaves and the multiplier $e(x)\ll 1+n$ bounds the number of outputs. For the remaining inputs $x>2^{2n}q_n$, at any fixed output $y$ the possible $x$ form a geometric tail up to a translation by $-1/3$, with consecutive ratios at least four. The row bound $\rho_n\le 2^n$ follows by the first-step sum. Hence the tail costs $O(2^{-n}/q_n)$ per output and $O(2^{-n})$ overall. Finitely many initial dates are harmless. In particular
$$
 \sum_{j,x}(1+j+\log x)^A |u_j(x)|<\infty
$$
since $x\le q_j$ on each source.

For the signed tails of $D_n$, either alternating on all integers or summing on odd integers, the error of cutting at $q_n$ is $O_A((1+n)^{-A})$. In the first case group the alternating series over translates of each residue modulo $q_n$. In the second case group consecutive blocks of $2q_n$ integers above the cut. The signed coefficients restricted to odds sum to zero on each such block and have total absolute sum $O_A(q_n(1+n)^{-A})$ by (3). Subtracting the left endpoint reciprocal in each block gives an extra summable inverse square in the block number.

## 3. Sign after grouping, including bounded components

A source $u_j(x)$ contributes $W_i(x)u_j(x)$ at $U^ix$ to $c_{i+j}$. Telescoping odd signed differences and using the tail bound in §2 gives
$$
 I_n=\sum_{j<n,x}u_j(x)\sum_{0\le i<n-j}W_i(x)+O(1),\qquad
 \delta=\sum_{j,x}u_j(x) W_\infty(x).                    \tag{5}
$$
The limit uses (4) and bounded convergence. If $x$ is eventually periodic then $W_\infty(x)=0$ since every factor on its terminal cycle is strictly below one. All such sources together contribute zero to the limit.

Group the escaping vertices into classes $C$ by eventual meeting under $U$ with arbitrary time offsets. Put $\delta_C=\sum_{j,x\in C}u_j(x)W_\infty(x)$. The signs of individual $u_j(x)$ can vary. We show that **each $\delta_C\ge0$**.

Choose a ray $y_r=U^r b$ in $C$ and define $h(x)=r-l$ if $U^l x=y_r$. It is well defined since the ray never repeats. At a fixed integer $k$ and large $n$, telescope $a_n(y_{n+k})$ at the fixed argument $y_{n+k}$ from time zero up to $n$. The initial term tends to zero as $y_{n+k}\to\infty$. The contribution of the $t_i$ tends to zero by dominated convergence, since $\|t_i\|_\infty\le 2^{i+1}/q_i$ and each fixed row vanishes at infinity. For the $c_i$ part, any one source visits this target at most once. Only $x\in C$ can do so. At sufficiently large $n$ for that source the visit occurs at date $j+n+k-h(x)$ and is counted precisely when $h(x)-j\ge k+1$. Thus by (4),
$$
 0\le\lim_{n\to\infty}a_n(y_{n+k})
  =\sum_{\substack{j,\ x\in C\\h(x)-j\ge k+1}} u_j(x) W_\infty(x).
$$
Send $k\to-\infty$ by absolute summability. This proves the required sign and $\sum_C\delta_C=\delta$.

## 4. Shifts in the gap sum

Set $E_m(x)=\sum_{i<m}e(U^i x)$ for $m\ge0$. The elementary estimates needed here are
$$
 m\le E_m(x)\le 2m+\log_2 x,\qquad
 E_m(x)\le\gamma m+o_x(m)\quad\text{on an escape}.       \tag{6}
$$
For the first upper bound use $3z+1\le4z$ and $U^m x\ge1$. For the second telescope the exact multiplication factors. Since $U^i x\to\infty$, the sum of the terms $\log_2(1+1/(3U^i x))$ is $o_x(m)$.

Telescoping $P_n$ using (2)–(4) now gives
$$
 P_n=\sum_{j,x}u_j(x)\sum_{0\le i<n-1-j}
               (2-e(U^i x)) W_{i+1}(x)+O(1).               \tag{7}
$$
Here $P_0$, $C_0$, the tails of §2 and all $v_j$ in the outermost application of $B$ cost $O(1)$ together. After division by $n$, the absolute value of each inner sum is at most $4+\log_2 x$ by (6), a summable majorant against the sources. For a fixed source one can replace $W_{i+1}$ by $W_\infty$ up to $o_x(1)$ after division. Indeed the initial finite sum divided by $n$ vanishes and the tail error is bounded by the same majorant times the tail supremum of $|W_{i+1}-W_\infty|$. This disposes of **all** bounded sources, regardless of the size of the gaps before the cycle.

Fix one escaping source in $C$. Up to $O_{j,x}(1)$ in its gap sum,
$$
 E_{n-1-j}(x)=E_{n+h(x)-1-j}(b)+O_{j,x}(1).
$$
For any fixed integer shift $d$, monotonicity and (6) give
$$
 \frac1L\sum_{N\le n<N+L}\frac{|E_{n+d}(b)-E_n(b)|}{n}
 \le\frac{|d| E_{2N+|d|}(b)}{LN}\to0 .
$$
The average is essential to this argument. The elementary bound (6) allows a single gap of size comparable to $n$.

It follows from (4) and dominated convergence, grouping the sources as in §3, that
$$
 \mathcal P(N,L)=
 \sum_C \delta_C\left(2-\frac1L\sum_{N\le n<N+L}\frac{E_n(b_C)}{n}\right)+o(1).
 \tag{8}
$$
To have a common majorant on the right choose $b_C$ the least odd integer of $C$, so that $\log b_C\le\log x$ for every contributing source. Equations (5) and (6), nonnegativity and dominated convergence for the tails of the series prove (1).

## 5. A direct truncation and its limitation

One can remove the large positive representatives in the **centered** parity test entirely. For $0<\sigma<1$ and $R_n=3^n/n^\sigma$, replacing $P_n$ by
$$
 \sum_{1\le y\le R_n} (-1)^{y+1}(\rho_n(y)-1)/y
$$
costs $O(1)$, and the truncation of $P_n-\ln 2$ alone costs $O_A(n^{-A})$ for every $A$. In fact one can use $R_n=3^n/n^D$ for **any fixed** $D>0$. Write $\rho_n-1=\sum_{j<n}(\rho_{j+1}-\rho_j)$. For each $j$, group the tail $y>R_n$ by residues modulo $q_j$. Alternation bounds the absolute sum by
$$
 R_n^{-1}\sum_{y=1}^{q_j}|\rho_{j+1}(y)-\rho_j(y)|
 \ll_B (q_j/R_n)(1+j)^{-B}.
$$
The exponential factor $q_j/3^n$ makes the sum $O_A(n^{-A})$ by (3) with $B>A+D+1$. In the other direction, any fixed number of initial representatives can be removed with $O(1)$ cost, since the limit of $\rho_n(y)$ at each fixed positive integer is finite. For the latter fact one can use the [summable weighted variation](../inverse/harmonic-trace.md#3-the-variation-and-the-exact-missing-mass) at odd $y$, then induct on the power of two dividing $y$ via the doubling recurrence at even $y$.

This upper estimate leaves the growing intermediate range. A stronger assertion that the first period or the infinite signed series is always nonpositive once $n\ge2$ already fails at depth 9. Also, ordinary trit averaging loses the dangerous initial representatives. For example replacing the increment at a residue by the mean of all three lifts erases it identically, including any charge concentrated at a small positive integer. A successful upper must control the lifts with their **actual reciprocal weights**.

## 6. Replay and controls

Run `python rigidity/checks/alternating_trace.py --check` at the repository root. The [script](checks/alternating_trace.py) imports the exact trit row generator from [the harmonic-trace verifier](../inverse/harmonic_trace.py). It checks 9,840 all-integer outputs by direct sums over $1\le b\le64$ with a geometric upper bound on the omitted branches. It checks the complete list of positive lifts for each tested odd input. At depth 9 it performs two reverse circuits of the doubling recurrence, rounding down in units of $10^{-12}$. The geometric error from the predecessor, the rounding and the initial condition is at most six units per trit row entry.

For the infinite series, in each residue $y=1,\ldots,M=3^n$ the positive factor multiplying $(-1)^{y+1}\rho_n(y)$ is
$$
 \sum_{i\ge0} \frac{(-1)^i}{y+iM}
  =\int_0^1 \frac{t^{y-1}}{1+t^M}\,dt
  =\sum_{d\ge0}\frac{M^d d!}{2^{d+1}\prod_{i=0}^d(y+iM)} .
$$
Expand $1/(1+t^M)$ geometrically in $(1-t^M)/2$. After $d$ terms the remaining magnitude is at most $2^{-d}/y$. The integer enclosures sum this error and the rounding errors. In particular the data give
$$
 -.022755<P_8<-.022704,\qquad
 .047857<P_9<.048005 .
$$
These finite signs decide neither side of the asymptotic test.

The argument requires the positive $3x+1$ rule. Under $3x-1$ the gap-one self-loop at 1 carries factor $3/2$, contradicting the discounted argument. Under $3x+5$ the trit branch $y=1,b=1$ requires $x=-1$. Planting a terminal at 5 deletes the entire list $1,2,4,8$ from that source while leaving the arithmetic row unchanged. These checks concern the transport identity, independently of the open upper in (1).
