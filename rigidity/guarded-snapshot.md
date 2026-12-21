# A power gain for snapshots that stay above a cutoff

**Paper theorem.** A target seen at most once in a window of $\sqrt k$ shortcut steps has probability $O(1/\sqrt k)$ at a fixed clock. If the trajectory must stay above an integer $B$, the probability has a further factor $B^{-0.0500444\ldots+\epsilon}$. The same gain applies to many targets at once if the set has no short return. The clock and the lower cutoff are both allowed to vary. A fixed small origin can still produce a large probability.

[First-exit estimates](exit-atoms.md) · [Earlier local comparison](local-transport.md) · [Exact checks](checks/guarded_snapshot.py) · [Data](evidence/guarded_snapshot.json) · [Handoff](handoffs/guarded-snapshot.json)

## 1. The event

Use $T(2a)=a$, $T(2a+1)=3a+2$. Let $k\ge5$, $X=2^k$, $N=X/32$. Choose a cell $(n,j)$ uniformly with $X\le n<2X$ and $0\le j<N$. Put $x=n+j$, $x_i=T^i x$. Set
$$
 \ell=\log_2 3,\qquad \nu=1-\ell/2,\qquad
 \gamma=1-H_2(1/\ell)=0.05004447\ldots .
$$
Fix $C>0$. Let $J$ be **any** integer in $[0,Ck]$. This includes the central clock $\lfloor k/\nu\rfloor$ for $C=5$. Let $E$ be a finite set of positive integers with
$$
 y\in E,\quad 1\le r\le \lfloor\sqrt k\rfloor
       \quad\Longrightarrow\quad T^r y\notin E. \tag{1}
$$
There is no size restriction on $y$, and $E$ may depend on $k$. Then for every $\epsilon>0$ and integer $B\ge2$,
$$
 \boxed{\quad
 \sqrt k\ \Pr\left\{ x_J\in E,\ \min_{0\le i\le J}x_i\ge B\right\}
 \ll_{\epsilon,C} B^{-\gamma+\epsilon}
                       +|E| B^{-1+\epsilon} .\quad} \tag{2}
$$
For $|E|\le B^{1-\gamma}$ only the first term is needed. No first exit above any particular cap is required. The probability is at the **specified** time, rather than averaged over times. The clock gain persists at arbitrarily slowly growing $B$.

For example let $E=\{y\}$ and suppose $\sqrt k\Pr(x_J=y)$ stays bounded away from zero with (1). For any sufficiently large fixed $B$, a positive fraction of this atom must pass through $[1,B)$ by time $J$. For that portion all remaining transitions are from a finite list of small starts. A proof of boundedness still needs control of those transitions. The proof below uses the [clock estimate from Tao (7.10)](../atg/tao-clock.md) and the counting method behind [the first-entrance bound](cut-flow.md#2-polynomial-cost-of-stopping-short).

## 2. A one-step comparison in an entire time window

For real $u$ let $D_t(u)$ be the average of
$$
 f_t(a)=\mathbf1\{T^t a\in E,\ T^i a\ge B\ (0\le i\le t)\}
$$
over integers $a$ in $I(u)=[2^u,5\cdot 2^u)$. For $t<0$ set $f_t=0$. Write
$$
 e_t(u)=D_t(u)-\tfrac12 D_{t-1}(u-1)
                    -\tfrac12 D_{t-1}(u+\ell-1)
$$
for $t\ge0$. Let $m=\lfloor\sqrt k\rfloor$. For any interval $W$ of at most $m+1$ consecutive nonnegative integers and every $A>0$ we have, for sufficiently large $u$ with $B\le 2^{u/3}$,
$$
 \boxed{\quad
 \sum_{t\in W}|e_t(u)|\ll_A u^{-A}+|E|2^{-u/3}.
 \quad} \tag{3}
$$
The constant is independent of the clock interval. It is crucial to sum the **absolute** errors at one real scale before paying for the subsequent random walk.

**Short times.** Take $q=\lfloor(u-2)/2\rfloor$. Each target has at most $2^t$ preimages under $T^t$. Thus the sum in (3) over times through $q+1$ is $O(|E|2^{-u/2})$. This includes $t=0$. In particular a large $y\in E$ need not be below the range of all these clocks.

**Long times.** For any fixed start $a$ and any such interval of clocks, the vector $(f_t(a))_{t\in W}$ has $\ell^1$ norm at most one by (1). On splitting the average by parity, even inputs are sent to $I(u-1)$ and odd inputs to a progression $3z+2$ with $z\in I(u-1)$ up to bounded endpoint changes. Counting and endpoint errors cost $O(2^{-u})$ in the **whole vector**. No initial point violates the guard.

Use the matched-offset proof of [the progression estimate (4)](local-transport.md#2-a-uniform-local-mean-identity) with $Q=3$ on this interval. We specify the uniformity it supplies. For any two offsets $c,c'\in\{0,1,2\}$ the two uniform starting laws $3z+c,3z'+c'$ can be coupled so that, except on mass $O_A(u^{-A})$, the two trajectories coincide after the **same** number of steps at most $q$. Indeed, follow each to the $(s+1)$-st odd departure where $s=\lfloor(u-1)/10\rfloor$, omitting clocks above $q$. The geometric clock tail and interval endpoint errors are exponentially small in $u$. The clock-preserving coupling of the terminal trit residues uses the short-trit estimate at one extra trit. Matching the integer quotients up to bounded translation then gives identical final integers. This coupling is chosen once for all clocks $t\in W$. Both paths remain above $B$ until meeting since every step leaves at least half the previous value and the starts are $\ge2^{u-1}$.

For $t>q+1$ the two vectors of $f_{t-1}$ therefore agree on the matched pairs. Elsewhere their difference has $\ell^1$ norm at most two by (1). Average the comparison over the three choices of $c'$, paying $O(2^{-u})$ for rounding to $I(u+\ell-1)$. Together with the short times this proves (3).

## 3. Averaging a small shift of the starting interval

Let $v$ be a large positive integer with $3\log_2 B\le v\le k/4$. The following bound is uniform in $J$ and $E$:
$$
 \sqrt k\ \Pr\{x_J\in E,\ \min_{i\le J}x_i\ge B\}
 \ll 2^{-v}\#\left\{2^{v-1}\le a<5\cdot2^v:
   \exists t\ge0,\ f_t(a)=1\right\}
 +O_A((1+|E|)v^{-A}). \tag{4}
$$
The right side counts possible **visits** at a smaller source. The factor $1/\sqrt k$ was obtained before forgetting which visit time was used.

For each $s\in[k-1,k]$, the interval $I(s)$ contains all addresses $x$. Each address has probability at most $1/X$, giving the upper $5\int_{k-1}^k D_J(s)\,ds$ before multiplying by $\sqrt k$. Let $U_i=s-i+\ell Z_i$ with $Z_i$ the count of heads in $i$ independent fair tosses. Stop on first reaching $U_i\le v$ at a date $\tau$. The landing lies in $(v-1,v]$. Using the definition of $e_t$ to iterate for at most $J+1$ steps gives
$$
 D_J(s)=\mathbb E\left[
  \mathbf1_{\tau\le J}D_{J-\tau}(U_\tau)
  +\sum_{\substack{0\le i\le J\\i<\tau}}e_{J-i}(U_i)
 \right]. \tag{5}
$$
The $i=J$ summand on paths still above $v$ is $D_0(U_J)$, since negative clocks were assigned zero. This is an averaging identity, with no claim that a trajectory resamples its parity bits.

For the errors at $U_i>k/2$ use (3) at a single clock, paying at most $O_{C,A}((1+|E|)k^{1-A})$ in total. On the lower range $v-1\le u\le k/2$, the integrated **unconditional** law of $U_i$ in (5), with $s$ uniform on $[k-1,k]$, has density bounded by
$$
 \frac{C_1}{\sqrt k}\exp\left(-c_1\frac{(i-(k-u)/\nu)^2}{k}\right).
 \tag{6}
$$
Here $C_1,c_1>0$ may depend on the upper clock constant $C$. To verify (6), $i$ must be at least $k/2-1$ and at most $Ck$. For fixed $u,i$ at most one $j$ satisfies $u+i-\ell j\in[k-1,k]$, since $\ell>1$. The Jacobian of the translation in $s$ is one. The density is bounded by
$2^{-i}\binom ij\ll i^{-1/2}\exp(-c(j-i/2)^2/i)$.
This follows from Stirling's formula for $j/i\in[1/4,3/4]$ and an exponential binomial tail for the rest. Substitution gives (6). Keeping a first-passage restriction can only lower the mass.

At each **fixed** $u$ group $i$ in consecutive blocks of length $m=\lfloor\sqrt k\rfloor$, beginning near $(k-u)/\nu$ in each direction. The maxima of the exponential factors in (6) on the blocks have bounded sum, uniformly in $u,k$. The remaining clocks $J-i$ in each block are consecutive. Apply (3) over each block and integrate for $v<u\le k/2$. The result is
$$
 \ll_A k^{-1/2}(v^{1-A}+|E|2^{-v/3}).
$$
This is the reason for integrating the starting location. Without changing variables to a common $u$, the local clock-window estimate would be applied at different scales in the same block.

For the terminal term use (6) on $u\in(v-1,v]$ with the same grouping. For each individual $a\in I(u)$ the sum of $f_{J-i}(a)$ in a block is at most one, and is zero unless some guarded visit occurs. Bound $\#I(u)$ below by a constant times $2^v$, enlarge the integer range to $[2^{v-1},5\cdot2^v)$, and integrate over this interval of $u$ of length one. This gives the first term of (4) after multiplication by $\sqrt k$. Increase the auxiliary error powers to absorb both preceding error estimates. This proves (4).

## 4. Counting the visits from the smaller source

Fix $0<\delta<\min(\epsilon/6,\gamma/6)$. Enlarge constants for bounded $B$. Choose an integer $v\asymp_\delta B^\delta$ with $v\ge3\log_2 B$ and above the fixed lower thresholds in the argument.

Suppose first that $k\ge4v$. Put $Y=2^v$. Except for $O_\delta(Yv^2 B^{-\gamma+\delta})$ starts in $[Y/2,5Y)$, every trajectory falls below $B$ by time $C_\delta v$. This is [the first-failed-stage count (9)](exit-atoms.md#3-replacing-the-source-by-actual-low-exits), with no upper cap. Use the largest dyadic at most $B$ as the final threshold, start at $8Y$ and allow $a\in[Y/2,5Y)$. Only the constant in the bounded number of odd counts at an intermediate landing changes. The requirement $B\gg_\delta v$ holds for all sufficiently large $B$.

For a hit of a specified $y$ at a specified $t\le C_\delta v$ with all states at least $B$, the multiplicative formula gives
$$
 a \le 2^t y/3^s
 = a\prod_{\substack{0\le i<t\\T^i a\ \mathrm{odd}}}
      \left(1+\frac1{3T^i a}\right)
 \le a\exp(t/(3B)), \tag{7}
$$
where $s$ counts odd steps. Thus for each $t,y$ there are $O_\delta(1)$ possible $s$, each with $O_\delta(1+vY/B)$ starts. Summing proves that the first term of (4) is at most
$$
 O_\delta\left(v^2 B^{-\gamma+\delta}
                      +v^2|E|/B\right).
$$
Increasing $A$ in (4) so that $A\delta>1$ proves (2).

If $k<4v$, use (7) at the original single time $t=J\le C k$ on $x\in[X,3X)$ instead. If the event is nonempty then $B\le3X$. At large $B$ we have $k/B\ll_\delta B^{\delta-1}$ and the number of starts for each $y$ is $O_{\delta,C}(1+kX/B)$. Multiplying by $\sqrt k/X$ proves the required $O_{\delta,C}(|E|B^{-1+3\delta/2})$. For bounded $B$ in this case, $k$ is bounded too. This completes the proof.

## 5. First hits with no restriction on returns

Replace $f_t(a)$ by the indicator that the trajectory stays at least $B$ through date $t$ and **first** visits $E$ at exactly that date. Then (2) holds with **no assumption (1)**. Indeed the indicator vector at each start has norm at most one over all nonnegative clocks together. In the long-time matching for (3), an extra error may occur if an arm visited $E$ before the meeting. Count by $|E|2^i$ preimages at each date $i\le q+1$ in each marginal. This costs $O(|E|2^{-u/2})$ in total. It also covers a hit at the initial state before the parity split. Equations (4)–(7) and the final count then apply unchanged. The same proof works for any specified positive visit number, which may vary with $k$.

For a nonrepeating target the ordinary fixed-time event is already a first hit. In an implementation that covers arbitrary candidate targets, the first-hit version allows rejection of a cell merely by finding an earlier occurrence on the path. Every large first-hit atom with a growing target still requires a visit to a bounded initial segment, in the precise sense of (2). An upper bound that loses track of the path after that visit can leave a full $1/\sqrt k$ probability at a single target.

## 6. Arithmetic replay

Run `python rigidity/checks/guarded_snapshot.py --check`. For $k=10,12,14$ the script chooses $J=\lfloor k/\nu\rfloor$ by exact powers of 3 and 4, follows all the addresses and counts the triangular multiplicities. It checks the integer product bounds on the paths with minimum at least 64. At $k=14$ the denominator is $8{,}388{,}608$ and $J=67$. Each entry in the table is a target integer followed by its cell count. The no-return test checks the next three steps here.

| Map | Largest first hit, $B=1$ | Largest no-return atom, $B=1$ | Largest no-return atom, $B=64$ |
|---|---:|---:|---:|
| $+1$ | 911, 153285 | 911, 153285 | 866, 59904 |
| $-1$ | 91, 65405 | 68, 372736 | 98, 43008 |
| $+5$ | 49, 74752 | 49, 723666 | 112, 35821 |
| $+1$ with 5 made absorbing | 911, 153285 | 911, 153285 | 866, 59904 |

The replay also measures the absolute one-step errors on **every** window of four consecutive remaining clocks starting at 5 and ending by 20 for a selection of targets. It takes $u=10$, $B=8$ and compares the two actual laws after $q=4$ common steps. For the genuine map and target 13, the largest window error is $8/12288$. The bound from the full difference of the two laws, including the factor $1/2$ in the odd arm, is $5338/12288$. This is a check of the vector accounting in (3). It gives no estimate of the asymptotic rate. The signed and shifted tests use their own affine intercepts in both the product formula and progression comparison. The absorbing modification cannot be used to infer a property of the original map.
