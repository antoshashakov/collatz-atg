# One first-exit value in one short interval of times

**Boundedness only.** Lean verifies the block implication in §1 with an interval of $27k+1$ times. The [single-time analysis](../inverse/exit-clock.md) on paper gives a smaller target. The decisive bound on the largest entry is open.

[Proof](../lean/ATG/ExitMass.lean) · [Ledger](../lean/LEDGER.md) · [Integer experiment](../checks/exit_cells.py) · [Tables](../evidence/exit-cells.json) · [Progress record](handoffs/exit-block.json)

## 1. A finite test for the official obligation

Use $T(2m)=m,\ T(2m+1)=3m+2$, $X=2^k$ and $N=X/32$. At cap $L\ge3X$ let $\tau=\tau_L(x)$ be the first time $T^\tau x>L$, with value infinity if there is none. Choose $(n,j)$ uniformly with $X\le n<2X$, $0\le j<N$, and set $x=n+j$. For $L<y\le 2L$ put

$$
 p_{L,k}(y,t)=\Pr\{\tau=t>k,\ T^t x=y\},\qquad
 B_{L,k}=\max_{y,0\le d\le L}\sum_{t=d}^{d+27k}p_{L,k}(y,t).
$$

The new [formal implication](../lean/ATG/ExitMass.lean) is

$$
 \boxed{\quad \liminf_{k\to\infty}\inf_{L\ge3X}B_{L,k}=0
     \quad\Longrightarrow\quad \text{NoDivergentOrbit}.\quad} \tag{1}
$$

Thus one may choose the cap arbitrarily at each selected scale, including $3X$. In particular the implementation that sums **all times separately for each exit value** and then takes a maximum also works. The earlier [late test](late.md) summed everything. No cycle has to be excluded. The quantifiers in Lean use positive tolerances and lower bounds on $k$. The backward implication for freely chosen caps follows by bounding the finitely many addressed orbits simultaneously.

Each array entry is computable. Positive starts inside the box that have not exited in the first $L$ steps have visited $L+1$ values from $[1,L]$ and must repeat. Every first exit is at most $2L$. A graph traversal with a memoized outcome and remaining distance for each integer in the box, followed by bucketing and sorting, costs $O(L+X\log X)$ operations on words of $O(\log L)$ bits. A sliding sum on each sorted bucket gives the maximum. There is no need to store $XN$ cells.

## 2. What the positive-predecessor argument has to supply

An arbitrary positive lower bound for starts which **eventually** visit a given integer need not control the height of the path to it. This argument uses the selected paths of [Mazur's positive-density construction](../lean/attribution/README.md). The [earlier paper argument](../inverse/prefix-cap.md) anticipated the use of these paths. Here a coarse linear clock permits an entirely formal proof with one initial parity count.

Suppose some positive orbit is unbounded. A positive value prime to three occurs on it, by halving to an odd value and applying the ordinary odd step. Every such tail is unbounded. The theorem [sheltered_anchor](../lean/ATG/ShelteredCount.lean) gives **one** positive anchor $a$ reaching this tail and $\delta>0$ with the following property. For every large $u$ there are at least $\delta Y$ starts $x\le Y=2^{40u}$ with an actual path to $a$ at some shortcut time $r$. Writing $x_i=T^i x$, the path satisfies, for some integer $D$ depending on it,

$$
 2^r a\le 2^{1000u}x,\qquad
 x_j\le 2^{2D}x_i\quad(0\le i\le j\le r),\qquad 2D+2\le5u. \tag{2}
$$

In particular $r\le1040u=26\log_2 Y$. Here are the additional steps checked in Lean.

1. On a reverse edge from a packet root $z$ at floor $b\ge200$ to a unit child $z'$, the imported incidence inequality gives $4^bz\le4\cdot3^bz'$. The integer inequality $4\cdot3^b2^{36\lfloor b/100\rfloor}\le4^b$ and the update $b\mapsto b+\lfloor b/100\rfloor$ therefore telescope. The last edge only needs $z'\ge z$. At the last parent of floor $b_*$, [floor_chain](../lean/ATG/MazurPath.lean) gives $36 b_*\le36 b_0+40u$ for a source below $Y$.
2. Every block uses at most $2b+1$ odd steps, hence at most $401\lfloor b/100\rfloor$ on a unit edge. Including the last block there are at most $500u$ odd steps for $u\ge 10 b_0+20$. One even step preserves $2^i x_i$, one odd step increases it by at most a factor four. This gives the clock bound in (2).
3. Each block increases a forward intermediate height by at most $2^D$, $D=2b_*+1$. Complete blocks have nonincreasing endpoint heights in forward order. Across a segment one pays at most two incomplete blocks. The [concatenation proof](../lean/ATG/CappedRise.lean) retains the start-to-interior bound separately to avoid multiplying the cost for every complete block.
4. The [modified census](../lean/ATG/ShelteredCount.lean) retains the selected sources before enlarging the set to all predecessors. Its proof preserves the original positive mass. The bounds in (2) do not depend on a model of random gaps.

## 3. Keeping intermediate heights inside the actual cap

Fix a large integer $B>4/\delta$. Write $k=40u+s$ with $B\le s<B+40$. For every sufficiently large $k$ the preceding conclusions apply. Remove from the starts in §2 any that exceed $L$ by step $40u$, at most $Y/B$ by the [stopped-slope bound](../lean/ATG/SlopeStop.lean).

Also remove those having more than $22u$ odd steps among the first $40u$. The integer weight $4^h3^{40u-h}$ for $h$ odd steps sums to $7^{40u}$ on the full interval through $Y$ by parity lifting. The ratio estimate of [steep_bound](../lean/ATG/TiltCount.lean) removes at most $Y/B$ when $u\ge6B$. On the remaining starts $T^{40u}x\le2^{35u+1}$. If the anchor visit is later, (2) bounds every remaining height through that visit by $2^{35u+1+2D}\le Y$. Thus at least $\delta Y/2$ starts reach $a$ without an earlier exit and survive at least $40u$ steps.

Because $a$ is unbounded it first exits at some $d\le L$ to some $y$. Every retained start first exits at $r+d$ to **this same $y$**. Double it $m$ times into $[X,2X)$ with $s\le m\le k$. These added steps are internal. The lifted time is $r+d+m>k$ and lies in $[d,d+27k]$. The [transfer to the actual overlapping matrix](../lean/ATG/ExitBlock.lean) and [finite relative-error count](../lean/ATG/RelativeError.lean) absorb repetitions in the lifting and the low multiplicities near the edge. They force $B_{L,k}$ bounded away from zero uniformly in $L$. This proves (1).

## 4. Arithmetic controls

Run `python checks/exit_cells.py --check`. The checker compares the table against entrywise paths at $k=10$ and the previous weighted histograms for genuine and modified odd shifts. At $k=18$ there are $2,147,483,648$ cells.

| Map and cap | All late cells | Largest single $(y,t)$ | Largest block | Largest block's exit |
|---|---:|---:|---:|---:|
| $+1$, $3X$ | 55,963,086 | 221,184 | 3,338,230 | 1,062,881 |
| $+1$, $64X$ | 25,447,102 | 81,920 | 1,120,456 | 11,904,774 |
| $-1$, $3X$ | 61,211,702 | 163,840 | 2,375,493 | 959,851 |
| $+5$, $3X$ | 65,961,800 | 294,912 | 4,069,246 | 1,008,931 |
| Planted ray, $3X$ | 1,244,944,494 | 32,735,232 | 1,188,981,408 | 933,217 |

For the last row start a ray at 5, moving to the largest odd integer at most $(3x+1)/2$ at each of its vertices. The ray strictly increases. All other edges are unchanged. There are just 16 changes through $3X$ in this experiment. The control preserves the even edges and the one-step growth bound. It violates the exact odd identity on the altered inputs. The finite counts do not certify any asymptotic claim.

The remaining task is an actual upper bound on the largest mass. The [light-exit estimate](../inverse/overlap-tail.md) already bounds the total contribution from small masses by a power of the threshold. The fact that only a few large masses are possible permits one persistent large exit value.
