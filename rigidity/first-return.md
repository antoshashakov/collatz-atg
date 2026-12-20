# An arithmetic construction of the finite Hankel matrices

[Exact clock checker](checks/clock_graph.py) · [Prefix checker](checks/first_return.py) · [Clock data](evidence/clock_graph.json) · [Prefix data](evidence/first_return.json) · [Handoff](handoffs/first-return.json)

**Paper result.** A deterministic computation of the two finite Hankel matrices at cap $L$ needs at most

$$
 C\,L^{H_2(\log_3 2)}(\log L)^{-3/2}
$$

unresolved first-return equations after local simplification. The rows have at most one successor apiece. A second exact compression joins intersecting forward prefixes. It removes whole infinite arithmetic families that are irreducible by the initial equal-or-shorter clock test. Neither the dimension bound nor the number of rows removed implies nonsingularity.

The open target is explicit. For cycles show the remaining matrix $I-Q$ is invertible over **any** field along an unbounded sequence of caps. For escape show that one specified nonnegative polynomial in $Q$ vanishes on the observed entries with suitable adaptive caps. These statements would give rank-one approximants with both errors zero. Nothing in the construction bounds the rank of an overlapping array by the number of terminal classes.

## 1. Keep the terminal conditions

Take $T(2n)=n$, $T(2n+1)=3n+2$, an integer cap $L\ge3X$ and the [two finite labels](hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). Stop the first time a path reaches 1 or leaves $[1,L]$. Put $\tau(x)=\infty$ for the other trajectories. For a finite $\tau$, remember which terminal was reached.

At $x$ other than a terminal take a horizon $r_x\ge1$. The default is $r_x=\lfloor\log_2 x\rfloor$. A fixed amount can be added or subtracted, retaining at least one step.

1. Read the prefix until the first terminal or strict descent below $x$ or the horizon, whichever comes first. A terminal fixes the outcome. A descent points to that smaller start.
2. If the prefix survived through $p=r_x$, let $z=T^p x$. Look for a smaller $y$ and $q\le p$ with $T^q y=z$, with no terminal touched on either prefix. If found, point to $y$. Searching only at $z$ suffices. An earlier admissible meeting can be continued to $z$ without increasing the clock difference.
3. Otherwise keep a row for $x$, pointing forward to $z$. Call this start active.

The exact-clock search can use $D_q(z)$, the least starting point whose $q$-step path to $z$ stays in the box and avoids 1. Start with $D_0(z)=z$ and take the minimum of the previous values at the allowed predecessors $2z$ and $(2z-1)/3$ when integral. Use infinity for an empty minimum. This costs $O(L\log L)$ elementary transitions with logarithmic horizons. The counts below concern the dimension of the remaining system. They make no sublinear runtime claim.

Every link $x\to y$ certified by $T^p x=T^q y$ preserves the outcome and has clock difference $p-q$. For a finite terminal time it satisfies

$$
 \tau(x)-\tau(y)=p-q.
$$

We stop on 1 **before** testing the merger and exclude candidates that already reached a terminal. This is why the identity is valid even for the trivial two-cycle. A genuine forward step has difference 1. On a tie $q=p$ the helper is smaller. Thus $(\tau,x)$ strictly decreases along all links on resolved inputs. In particular the rewrites cannot manufacture cycles on such inputs.

Every nonactive link goes to a terminal or a smaller integer. Substitute those links by increasing start to get the first active row or terminal $a(x)$ for every $x$. A first-return system on just the active rows is already possible, with successor $a(T^{r_x}x)$.

## 2. An elementary bound on the number of rows

Let $\alpha=\log_3 2$, $\rho=H_2(\alpha)=0.94995\ldots$, with $H_2$ binary entropy. In a shell $2^k\le x<2^{k+1}$ keep the first $r=k-O(1)$ steps within the horizon, taking $r\le k$. If $x$ survives without descent, and $s_j$ denotes the number of odd inputs among the first $j$ steps, then

$$
 1\le \frac{T^j x}{x}
 = \frac{3^{s_j}}{2^j}
 \prod_{\substack{0\le i<j\\T^i x\ \mathrm{odd}}}
 \left(1+\frac1{3T^ix}\right)
 \le 3^{s_j-\alpha j}\exp\!\left(\frac{r}{3\cdot2^k}\right).
$$

In particular $S_j=s_j-\alpha j\ge-1$ for every $j\le r$. Each length-$r$ parity word occurs on exactly one residue modulo $2^r$, by successively exposing each input bit through an odd leading coefficient. The number of possible words is $O(2^{\rho r}r^{-3/2})$.

Here is a proof of that count for completeness. Give the letters independent odd probability $\alpha$. This centres $S_j$. For an integer $u\ge-1$ restrict to $S_r\in[u,u+1)$. The first third must stay above $-1$ and the last third in reverse order must stay below $u+2$. These requirements cost at most $O(1/\sqrt r)$ and $O((u+3)/\sqrt r)$, respectively. To see the first type of bound, stop a centred bounded-step walk at the first exit from $[-a,\sqrt r]$ or at the end of the third. Its stopped mean is zero. The probability of exiting at the top is at most $(a+1)/\sqrt r$. Its expected stopped time is at most $(a+1)(\sqrt r+1)/(\alpha(1-\alpha))$, by the stopped second moment and the range $[-a-1,\sqrt r+1]$. Hence survival above $-a$ costs $O((a+1)/\sqrt r)$. Reflect to use the other direction.

Given these two thirds, the middle sum must fall in an interval of length one, with probability $O(1/\sqrt r)$ by the maximal binomial mass. Thus the probability in the band is $O((u+3)r^{-3/2})$. Each word there has probability at least $2^{-\rho r}(\alpha/(1-\alpha))^u$. Sum over $u$ and use the bounded number of input lifts per word. The shell bounds sum geometrically, proving the asserted cap bound. More generally $r_x=\max(1,\lfloor c\log_2 x\rfloor)$ with fixed $0<c<1$ gives $O_c(L^{1-c(1-\rho)}(\log L)^{-3/2})$ by the same proof with $2^{k-r}$ lifts.

The exponent and ballot scale have precedents in the campaign. Compare [complete winners](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e5f88eb87) for a stronger, different comparison model, and [all-prefix survivors](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a9eff6ca45). The new use here is an exact finite system with two boundary conditions, followed by simultaneous removal of active rows.

## 3. Join overlapping forward paths

Use **all real edges** of each active prefix, not the shorter helper links, to form a partial function on the cap. Its weak components each have a unique sink or a genuine cycle. Retain one index per such component. Write $J(x)$ for the component of an active $x$. Extend the address function to the other starts by following $a(x)$ and then taking $J$ if necessary. Denote the resulting address by $b(x)$, with the two terminals retaining their own addresses.

* For a component with sink $s$, take successor $b(s)$. The sink cannot be active because each active point has a nonempty real prefix.
* For a component with a genuine cycle take a self-loop.

Write $Q$ for the zero-one matrix of successors between component indices. A row whose successor is terminal is zero. With $K$ indices, write $e$ for the column indicating a direct exit successor and $\mathbf1$ for the column of ones.

**Exactness.** All starts sharing an address have the same outcome. Every finite-time sink transition to another component strictly decreases the sink's remaining time. Indeed substitution from $s$ cannot increase $\tau$ and the next active start follows at least one real step to its own sink. A periodic component cannot be reached on a finite-time path. Conversely, an infinite-time start cannot be assigned to a terminal, so finiteness forces a cycle in the reduced system.

It follows that the two labels on a component are exactly

$$
 c_L=\mathbf1-Q^K\mathbf1,\qquad
 b_L=\mathbf1-\sum_{j=0}^{K-1}Q^j e. \tag{1}
$$

The symbol $b(x)$ for an address is distinct from $b_L(x)$ for the bit. Apply (1) at address $b(i+j)$ for each matrix entry, using the specified terminal bits on direct terminal addresses. An empty system has no unidentified entries.

**Cycle certificate.** $\det(I-Q)=1$ if the graph is acyclic, by topological sorting. Otherwise it is 0, since the indicator of the basin of a directed cycle is fixed by $Q$. These assertions hold over every field. Invertibility at arbitrarily large caps implies every observed cycle bit is one. The rank-one matrix then proves `noNontrivialCycle` by [the finite targets](../lean/ATG/Targets.lean).

**Escape certificate.** For arbitrarily large dyadic $X$ choose $L\ge3X$ so that none of the observed addresses is a direct exit and

$$
 \sum_{j=0}^{K-1} (Q^j e)_{b(i+l)}=0
$$

at every nonterminal address for $X\le i<2X$, $0\le l<X/32$. This gives the other rank-one matrix and `noDivergentOrbit`. There is no condition on the cycle components. These are construction targets. An estimate of the number of rows alone controls neither certificate.

## 4. Which unresolved rows disappear?

For $3x+1$, every active $x\equiv2\bmod3$ has an active smaller odd predecessor $y=(2x-1)/3$ in the same component, provided $r_y\le r_x$. To see this, $Ty=x$, and the prefix from $y$ through its own horizon therefore never descends or reaches a terminal. If $z<y$ meets this prefix at clock $p$ using $q\le p$ steps, then $q=0$ is impossible. Otherwise $Tz<x$ by the odd branch bound, and $Tz$ would meet $x$ by clocks $q-1\le p-1$, contradicting activity. This proves the claim, including ties.

For the default and all the monotone horizons above, each joined component thus contains an active start outside residue 2. If $A$ is the active set, we obtain the uniform bound

$$
 K\le |A|-|\{x\in A:x\equiv2\bmod3\}|.
$$

This counts removals without double charging even for a long string of consecutive odd moves. The next [arithmetic families](active-families.md) include examples provably left by the initial search and eliminated at this step, plus an extension to the residue $1\bmod3$.

## 5. A separate way to pay for longer helper clocks

The arithmetically natural candidate $y<x$ can have $q>p$. Using it without a clock check can fake a cycle. Take $x=5,y=3,p=1,q=2$. Both paths end at 8. The artificial link $5\to3$ followed by $3\to5$ gives a spurious cycle although both starts reach 1.

Here is one safe construction, tested separately from §3. Start from §1. Give every real internal edge cost 1 and every chosen link cost $p-q\ge0$. Give every source $u$ initial price $16\lfloor\log_2 u\rfloor$ and let $h(v)$ be the least initial price plus path cost to $v$ on this graph. Any nonnegative initial schedule works. For every old link $x\to y$, $h(y)\le h(x)+p-q$. Keep all of them except where replacing a still active row by a smaller helper with

$$
 h(y)+q<h(x)+p.
$$

On finite-time inputs $(\tau+h,\tau,x)$ now decreases lexicographically. This permits simultaneous longer clocks without invalidating the older reductions. In the first-return graph use the actual signed sums of $p-q$ along the substituted links. Any directed cycle has strictly positive total clock. Each constituent inequality is weak in the first coordinate, and every new long link is strict there. If no new link occurs, ordinary forward jumps already ensure positivity. A cycle cannot be created on resolved starts. Use (1) directly on the remaining rows without the additional joining of §3.

For example $T^6(111)=425=T^{17}(103)$. At cap 1,536 the displayed price gives $h(111)=96$ and $h(103)=75$. Both clocks fit and $75+17<96+6$. At cap 12,288 the price reduces 103 rows to 99. Extending the initial horizon by 12 instead leaves 15 rows and this price removes none of those 15. These gains are separate. They cannot be added.

## 6. Tests and the next missing arithmetic step

Run `python rigidity/checks/first_return.py --check` and `python rigidity/checks/clock_graph.py --check`. Each script checks all starts in eight small graphs against independent terminal tracing. At cap 49,152 the first script joins 246 active starts into 130 rows, including 83 compulsory odd predecessors. For cap 3,072 the $3x-1$ control has periods 3 and 11 away from 1, and $3x+5$ has periods 2, 5 and 5. Both leave $\det(I-Q)=0$ as required. Planting a terminal of a different colour at 3 or 5 gives full rank on the tested window despite invertibility. The extra terminal changes (1) by a nonzero source column. It cannot be suppressed. At cap $3X$ the ordinary escape ranks in the checks are full, as [large early peaks require](hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps).

The most direct next task is a well-founded comparison on the **sinks**. It is enough to assign an integer weight decreasing along every nonterminal successor and to rule out cycles inside the real prefix union. A proof using only the sublinear dimension bound would also apply to signed controls that fail. No infinite-scale inversion or general escape estimate is proved here.
