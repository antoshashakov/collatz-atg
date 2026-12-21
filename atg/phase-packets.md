# A moving minimum and two clocks on a single escape

**Paper result for boundedness.** All estimates in this note are necessary conditions for an unbounded component. They do not yet exclude the component. The tests use the true shortcut map throughout. A sizeable strict change in harmonic mass forces a *small* number of states near the future minimum, exactly where a short-interval comparison can lose its gain.

## 1. The weighted clocks

Use $T(2x)=x$, $T(2x+1)=3x+2$ and $\gamma=\log_2 3$. Suppose that $b$ has an unbounded orbit and let $C$ consist of the positive integers whose forward paths meet that orbit. All paths here have distinct states and tend to infinity. For $x\in C$, choose $i,j\ge0$ with $T^i x=T^j b$. If $o_i(x)$ counts odd departures in the first $i$ steps, put
$$
 h(x)=j-i,\qquad p(x)=o_j(b)-o_i(x).
$$
The meeting point may be advanced without changing either integer, so both are well defined. Advancing $x$ by one increases $h$ by one and $p$ by the departure parity. Write
$$
 W(x)=\prod_{i\ge0,\ T^i x\ {\rm odd}}\frac{3T^i x}{3T^i x+1},
 \quad q(x)=\frac{W(x)}x,\quad \theta=\frac b{W(b)},
 \quad N_{t,p}=\theta\,3^p2^{-t}.
$$
The [reciprocal packing argument](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path) gives an absolute $c_0>0$ with $c_0\le W(x)\le1$ on *every* escape. Since $q(x)=3^{x\bmod2}q(Tx)/2$, on
$F_{t,p}=\{x\in C:h(x)=t,\ p(x)=p\}$ we have exactly $1/q(x)=N_{t,p}$. Define
$$
 r_{t,p}=\frac{|F_{t,p}|}{N_{t,p}},\qquad
 S_t=\sum_p r_{t,p},\quad
 m_t=\min_{x\in C,\ h(x)\ge t}x,\quad D_t=m_t S_t.                \tag{1}
$$
Each fiber is finite since its elements are at most $N_{t,p}$. Every integer $t$ occurs, by advancing $b$ or doubling it repeatedly. The positive, nondecreasing $m_t$ tends to infinity since each bounded integer has only one clock.

The odd-clock, unweighted precedent is [Principia n-1ec045a3e0, (2)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1ec045a3e0). Here let $B$ denote the shortcut transfer on trit functions
$$
 Bg(y)=\tfrac12g(2y)+\tfrac32\mathbf1_{y\equiv2\bmod3}g((2y-1)/3).
$$
Given $y\in C$ with $h(y)=t+d$, the full mass at $h=t$ reaching $y$ in $d$ steps is $q(y)B^d1(y)$, by positive predecessor enumeration. In particular
$$
 0<S_t=\lim_{d\to\infty}q(T^{t+d}b)\,B^d1(T^{t+d}b)<\infty,\qquad
                   S_t\longrightarrow0\quad(t\to+\infty).        \tag{2}
$$
Indeed the increasing preimage sets exhaust $\{h=t\}$. At their endpoint $W(T^{t+d}b)\to1$, and [the shortcut source identity (9)](../rigidity/shortcut-trace.md#4-the-limiting-charges) gives the finite limit and its decay by a summable series. The same argument shows $\sup_{t\in\mathbb Z} S_t<\infty$.

## 2. A positive lower bound for inverse mass at exact shortcut time

We use [the two-clock arrival estimate (1)–(3)](../research/arrival-kernel.md) with $\gamma<\kappa<2$. In that notation, for all positive **odd** $a$ prime to three and all $d\ge0$,
$$
                            B^d1(a)\gg 1 .                        \tag{3}
$$

Here are details about uniformity. The total cone masses $\sum_s J_r(a,s)$ converge uniformly in trit residues, by summability of (1) of that estimate. Each term at fixed $r$ depends only on $a\bmod3^r$, so the limit $J_\infty$ is continuous on $\mathbb Z_3$. Its Haar mean is strictly positive. At finite $r$ averaging over residues cancels the $3^r$ factor in each weight, giving the probability that geometric gaps of law $2^{-g}$ have all partial sums $P_i\ge\kappa i$ through $r$. For a small $\lambda>0$, $\mathbb E\exp[-\lambda(g-\kappa)]<1$. After a sufficiently large first gap, the sum of the exponential upper bounds on all subsequent failure probabilities is less than one. This proves the positive mean.

Choose a residue class modulo $3^l$ with $J_\infty\ge c>0$ everywhere on it. From any trit unit $a$, a first gap $2\le e\le 2\cdot3^l+1$ makes $(2^ea-1)/3$ belong to that class. Indeed $2$ has order $2\cdot3^l\bmod3^{l+1}$ by $v_3(4^{3^j}-1)=j+1$, the latter by induction using the binomial expansion. The first gap and any subsequent cone word still satisfy the cone, so $J_\infty(a)\ge 3\cdot2^{-e}c$ uniformly. Now use (3) of the arrival estimate with $|r-d/2|\le\sqrt d$. The geometric convolution $\binom{d-1}{r-1}2^{-d}$ is bounded below by a constant times $1/\sqrt d$ there for large $d$, by Stirling. The $O(1/d)$ error is smaller. Each such inverse word ending with a total of $d$ shortcut steps supplies a distinct odd ancestor counted by $B^d1(a)$, with weight $3^r2^{-d}$. Summing gives (3) for large $d$. At bounded $d$ use the even predecessor at every step.

## 3. Packing all later phases

There are absolute constants such that, for every integer $t$ and $M\ge1$,
$$
 \begin{split}
 &\#\{x\in C:h(x)\ge t,\ M\le x<2M\}\ll M S_t,\qquad D_t\gg1,\\
 &\sum_{j\ge0}\frac1{T^j x}\ll S_t\quad (x\in C,\ h(x)\ge t),\\
 &\sup_{u\ge t}S_u\ll S_t.
 \end{split}                                                     \tag{4}
$$
The individual path estimate also controls the **physical width** of every later joint fiber:
$$
 x\in F_{u,p},\ u\ge t\quad\Longrightarrow\quad
          0\le N_{u,p}-x\ll N_{u,p}S_t .                           \tag{5}
$$

First take any finite collection of distinct marked odd units $y$ with $h(y)\ge t+6$. Connect each to the first later mark along its path if one exists. This is a forest oriented towards its roots. At a mark with zero or one incoming edge, choose one of its odd predecessor branches
$z_e=(2^ey-1)/3$ with $1\le e\le6$ and $3\nmid z_e$. At least two are available, by the order modulo nine. In the one-edge case avoid the last odd predecessor used by that edge. No earlier marked trajectory passes through the chosen branch before reaching the mark. The sets of phase-$t$ ancestors through all chosen branches are disjoint. Indeed if one path included two branches, the earlier mark would force an incoming edge using the later branch. Here consecutive odd sites of a path are separated only by even sites, so a mark cannot be strictly between $z_e$ and $y$.

By (3) each selected set costs at least a constant times $q(z_e)=3\cdot2^{-e}q(y)$. Thus the sum of $1/y$ over marks with at most one incoming edge is $O(S_t)$. The number of remaining marks is at most the number of leaves by counting edges. In a common octave this gives the first estimate for odd units. On a single path there are no branching marks, giving the second estimate on odd units by exhaustion. For the first six layers, $\sum_{h=t+i}q\le2^i S_t$ by taking only $2^iy$ as ancestor, so these layers obey both bounds too.

An odd nonunit $z$ goes in $e\ge1$ shortcut steps to an odd unit $y=(3z+1)/2^e$. For $z$ in a given octave the images at fixed $e$ lie in a bounded number of octaves at scale $O(M2^{-e})$, and the map with $e$ fixed is injective. Sum the geometric series. For a whole path only its first odd site can be a nonunit, and $1/z\le2/y$. Initial powers of two are removed by another geometric sum for the count, and on a path the reciprocals in each halving run total at most twice the reciprocal at its final odd site. The first two bounds of (4) follow, including $D_t\gg1$ by taking $M=m_t$.

For the last bound, for any *one* $u\ge t$ the ancestors of distinct odd units at that phase are disjoint, so their total $q$-mass is $O(S_t)$ by (3). Sum $3\cdot2^{-e}$ over all gaps to bound the odd nonunit mass, now using the unit bounds at $u+e$. Sum $2^{-j}$ for initial halvings to bound the entire phase. Finally $1-W(x)\le\sum_{j\ge0}1/(3T^jx)$ and $x=N_{u,p}W(x)$ give (5).

## 4. An integer heat equation and its actual error

Let $n_{u,p}=|F_{u,p}|$, $c_{u,p}=\#\{x\in F_{u,p}:x\equiv2\bmod3\}$, and set
$$
 e_{u,p}=\frac{3c_{u,p}-n_{u,p}}{2N_{u,p}} .
$$
The two predecessor branches give integer identities and the corresponding weighted identities
$$
 \begin{split}
 n_{u-1,p}&=n_{u,p}+c_{u,p+1},\\
 r_{u-1,p}&=\tfrac12(r_{u,p}+r_{u,p+1})+e_{u,p+1},\\
 S_{u-1}-S_u&=\sum_p e_{u,p}.
 \end{split}                                                      \tag{6}
$$
All sums at a fixed time converge absolutely since $|e_{u,p}|\le r_{u,p}$.

For every fixed $A>0$, every $Z\ge1$ and $u\ge t$,
$$
 \sum_{p:\ N_{u,p} S_t\ge Z}|e_{u,p}|
      \ll_A S_t(\log(2+Z))^{-A},\qquad
 |S_{t-1}-S_t|\ll_A S_t(\log(2+D_t))^{-A}.                        \tag{7}
$$
In particular if $|S_{t-1}-S_t|\ge\epsilon S_t$, some state at **exactly** $h=t$ has $N_{t,p}\le C_\epsilon/S_t$. Across all phases $h\ge t$ together there are only $O_\epsilon(1)$ states in $[1,C_\epsilon/S_t]$, by summing (4) over the octaves. When $S_{t-1}>(1+\epsilon)S_t$, at least one such cell has $3c_{t,p}>n_{t,p}$, so there is a genuine positive odd predecessor there. All constants are asymptotic.

To see (7), use the [matched-progression proof](../rigidity/local-transport.md#2-a-uniform-local-mean-identity) with modulus three, or [the same-clock trit estimate](tao-clock.md). On an interval of length $B\ge2$ of positive integers it gives
$$
 \left|\sum_{x\in I}\mathbf1_{F_{u,p}}(x)
                   (3\mathbf1_{x\equiv2\bmod3}-1)\right|
          \ll_A B(\log(2+B))^{-A}.                               \tag{8}
$$
In detail, compare two of the three progressions. Take $n=\lfloor\log_2(B)/10\rfloor$ and stop each after its $(n+1)$st odd shortcut departure. The joint comparison keeps the shortcut time and the odd count, and matches the final integers except on $O_A((\log B)^{-A})$ of the samples. There is no cap. A matched pair has the same component and both initial clocks agree if that component is $C$. Thus the proof for an invariant bit applies to the fiber indicator despite its changing label on a single edge. Rounding the interval endpoints costs $O(1)$. This argument also permits summing absolute discrepancies over disjoint cells on the **same** interval, by the same coupling.

By (5) each fiber is covered by one interval of length $O(1+N_{u,p}S_t)$. If it is occupied, $N_{u,p}S_t\ge D_t\gg1$. Taking the interval at least two in length, (8) gives
$$
 |e_{u,p}|\ll_A S_t(1+\log(2+N_{u,p}S_t))^{-A}.
$$
At fixed $u$ the $N_{u,p}$ increase by factors of three. Sum with one additional power to prove (7), using $Z=\max(1,D_t)$ and (4) in the bounded range.

This estimate alone excludes $D_t\ge \exp(t^\eta)$ eventually for any fixed $\eta>0$. Otherwise choose $A>1/\eta$ in (7), so $\sum_t|\log(S_{t-1}/S_t)|<\infty$ on that tail, contradicting (2). More generally every escaping component requires
$$
       \sum_{t\ge1}(\log(2+D_t))^{-A}=\infty
              \quad\text{for every } A>0.                        \tag{9}
$$
The logarithm contains $S_t$ via $D_t$. Replacing it by $\log m_t$ would give a stronger exclusion without justification. A one-point cell at $N\asymp m_t$ contributes at least $1/(2N)$ to the absolute error and $S_tN$ could be bounded.

## 5. The bottom occupied cells

Use either **all** states or only the units $3\nmid x$. In this section append a star to quantities for the chosen population. Let
$$
 P_t^*=\min\{p:F_{t,p}^*\ne\varnothing\},\quad
 G_t^*=F_{t,P_t^*}^*,\quad b_t^*=\theta\,3^{P_t^*}2^{-t}.
$$
These are defined at every integer date. To see this for units choose a unit on the ray after any odd step, then double as needed. The lower bound $N_{t,p}\ge1$ ensures the minimum exists. There is an exact two-letter restriction
$$
 \epsilon_t^*=P_{t+1}^*-P_t^*\in\{0,1\},\qquad
             b_{t+1}^*/b_t^*=3^{\epsilon_t^*}/2.                 \tag{10}
$$
Indeed every site has the even predecessor $2x$ in the same population, and the populations are forward invariant.

* A 1 forces **every** member of $G_t^*$ to be odd. The forward map injects them into $G_{t+1}^*$. The image consists exactly of those later members with an allowed odd predecessor.
* A 0 forces **no** member of $G_{t+1}^*$ to have an allowed odd predecessor. The map $y\mapsto2y$ takes this later bottom bijectively to the even part of $G_t^*$. Other bottom sites at $t$ may go up one cell above bottom at $t+1$.

For all states a zero excludes $y\equiv2\bmod3$ in the next bottom. Two consecutive zeroes force the terminal bottom to be supported on multiples of three, since both $y$ and $2y$ must avoid that residue. For units the excluded residues are $2,8\bmod9$, the cases $y\equiv2\bmod3$ in which $(2y-1)/3$ is a unit. The longest consecutive run avoiding them in the cyclic doubling order $1,2,4,8,7,5$ has length three. Thus **four consecutive zeroes in the unit boundary are impossible**. Unit and full boundaries can differ: a nonunit attaining $P_t$ for the full population can have no odd antecedent. Its next odd departure reaches a unit. In fact
$$
                 P_t\le P_t^\times\le P_t+1 .                    \tag{11}
$$
Follow any bottom member until and including that first odd departure. Double its unit endpoint back to clock $t$. This constructs a unit site of odd clock $P_t+1$.

There is a stronger rule at some dates. Let $\mu_t=\min_{u\ge t} b_u$ for the full population. The minimum exists since $b_u\ge m_u\to\infty$. It satisfies
$$
              m_t\le\mu_t\le m_t/c_0,\qquad
              \mu_t S_t\asymp D_t .
$$
Each bottom value is distinct at distinct dates by unique factorization of 2 and 3. Thus the dates with $b_t=\mu_t$ are infinite, and at such a date every path from $G_t$ has
$$
       3^{o_j(x)}>2^j \qquad(j\ge1),\qquad x\in G_t.             \tag{12}
$$
This follows by comparing future corrected heights with $\mu_t$. The first **two** departures must both be odd. Every member of $G_t$ is then $3\bmod4$. Since all odd sites have
$$
 N_{h(x),p(x)}-x
    =\sum_{j\ge0,\ T^j x\ {\rm odd}}
          \frac{2^j}{3^{1+o_j(x)}}\ \ge\ 1,                     \tag{13}
$$
the bottom has cardinality at most $1+\lfloor(\max_{x\in G_t}(b_t-x)-1)/4\rfloor$. In (13), telescope the forward affine identity and use $2^j\ge 2^{o_j(x)}$ at each odd departure. The upper bound (5) makes this cardinality $O(D_t)$.

If $D_t\le D$ at a sequence of dates, the corresponding future minima $b_u=\mu_t$ have $D_u\ll D$ by (4). They also satisfy a uniform finite count on **the entire forward tail**. For any fixed $K$,
$$
 \#\{x\in C:h(x)\ge u,\ x\le K b_u\}\ll K D.                     \tag{14}
$$
This follows by summing (4) at the original date $t$. For example, all paths from the bottom at $u$ together have at most $O(KD)$ distinct visits below $K b_u$. It gives no bound on the date of their *last* such visit.

A prescribed full-population bottom site $x$ at time $t$ maximizes the odd count of every prefix among all positive starts at time $t$ reaching that same endpoint at that same date. Indeed a higher count from another start would force a strictly smaller odd clock at $t$. This test depends on the chronological order of the bits, unlike (12).

## 6. A compulsory extra branch beyond the all-odd limit

The initial run exclusion itself is [n-43028b250a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-43028b250a) for a canonical winner. This argument uses the same competing path at a moving minimum. See [DreamingOfClouds' free halving, n-dd92c92317](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-dd92c92317), [the companion charts in n-1e1ae7a56e](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1e1ae7a56e) and [the predecessor bound in n-8b8e0fd8ba](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8b8e0fd8ba). The application here counts disjoint sources at one fixed shortcut time, even if the first even departure is arbitrarily far away.

Take a full bottom at a corrected future minimum, $b_t=\mu_t$, and $x\in G_t$. Write
$$
 r=v_2(x+1),\qquad x=2^r v-1,\quad v\ {\rm odd},\qquad
 y=T^r x=3^r v-1 .
$$
Then $r\ge2$ by (12), and $r$ is finite by **positive integrality**. Necessarily $y\equiv2\bmod4$. Indeed if $4\mid y$, take $z=(x-1)/2$. The first $r-1$ odd steps of $z$ reach $3^{r-1}v-1$, an even integer. Its half is odd because $3^rv\equiv1\bmod4$. The next odd step reaches $y/4=T^{r+2}x$. Thus $z$ reaches this site in $r+1$ steps with the same $r$ odd departures as $x$. This puts $z$ at $h=t+1$ and corrected height $b_t/2$, contrary to minimality.

In the remaining case $y\equiv2\bmod4$, take $w=3x+2$. Then $T^r w=3y+2$, and
$$
 T^{r+2}x=(3y+2)/4=T^{r+2}w .
$$
The last two parities are $01$ for $x$ and $00$ for $w$. Consequently $h(w)=t$ and $q(w)=q(x)/3$. The site $3x+1$ is also at $t$ with weight $q(x)/3$ since its first halving reaches $Tx$. Thus the cell just above bottom contains two adjacent integers.

To price the full packet write
$$
 f_i=(2/3)^i B^i1(-1),\qquad
 f_{i+1}=f_i+\tfrac13(2/3)^i B^i1(-2).
$$
Here the arguments are trit residues, with no assumption of escape for negative inputs. The two targets $y,3y+2$ at phase $t+r$ are distinct and both $-1\bmod3^r$. All their respective $r$-step ancestors are counted at $h=t$ with total weights $q(x) f_r$ and $q(w) f_r$. Hence
$$
                   b_t S_t\ \ge\ \tfrac43 f_r
                         \ \ge\ \tfrac43 f_2=\tfrac{52}{27}.     \tag{15}
$$
The extra factor $4/3$ is uniform even in the limit $r\to\infty$. It would be lost by first replacing the growing odd prefix by the formal all-odd trajectory at $-1$.

In fact the same bound is available from **every** starting date up to a constant from (4), by moving to its later corrected minimum. At each actual corrected minimum itself, $m_t\ge b_t(1-O(S_t))$ by (5) applied to a minimizer of ordinary height. Thus $D_t\ge52/27-o(1)$ along all such dates. The inequality is a restriction on bounded-width escape, not a proof of unbounded width.

### 6.1. A second positive branch

We can strengthen (15) without a large computation:
$$
                     b_t S_t\ge 59/27.                            \tag{16}
$$
If $r\ge4$ then (15) gives at least $4 f_4/3=532/243>59/27$. For $r=2,3$ set $v'=y/2$, an odd integer at phase $t+r+1$ with corrected height $b_t(3/2)^r/2$. Its own first odd run is finite. If it ends at a multiple of four, apply the preceding shorter-input construction at $v'$ to get a future site of corrected height $b_t(3/2)^r/4<b_t$, impossible. The construction works also when this next run has length one, with zero initial odds on the shorter arm. In the other case $3v'+2$ is at phase $t+r+1$ and has price $q(v')/3$.

At this phase the two packets in (15) have arrived at $v'$ and $3v'+1$, both different from $3v'+2$. The new charge at $t$, multiplied by $b_t$, is therefore at least
$$
 \frac{2}{3(3/2)^r}B^{r+1}1(3v'+2)
      =\frac{2}{3(3/2)^r}B^{r+1}1(1/2).
$$
Indeed $3v'+2=(3^{r+1}v+1)/2$ and we may use the inverse of two in the trit ring. For $r=2,3$ respectively, $2^{r+1} B^{r+1}1(1/2)=7,7$ by direct recursion. With $f_2=13/9,\ f_3=43/27$ the total lower bounds are $59/27$ and $179/81$. This proves (16).

### 6.2. What further iteration has to pay

For $j\ge0$ write $p_j=o_j(x)$, $A_j=3^{p_j}2^{-j}$, $x_j=T^j x$. The unrestricted predecessor comparison originated in [n-b11471413a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b11471413a), with longer-window analyses [n-8c6b8b9769](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8c6b8b9769) and [n-9e5f88eb87](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e5f88eb87). At the moving minimum one can still use every competing clock up to the current one, giving
$$
   M_j(x_j)=A_j,\qquad
   M_j(a)=\max_{\substack{0\le i\le j\\T^i z=a}}
                \frac{3^{o_i(z)}}{2^i}.                          \tag{17}
$$
Indeed any larger factor would give a positive site at phase at least $t$ of corrected height below $b_t$. At $i<j$ equality is impossible by unique factorization. This compares the true paths with **all shorter arrival clocks**, not just identical words.

The exact charges have the increasing limit
$$
               \frac{B^j1(x_j)}{A_j}\ \uparrow\ b_tS_t.           \tag{18}
$$
All the ancestors used here eventually unite with the path of $x$, and the increasing sets exhaust $h=t$. Thus (17)–(18) give finite arithmetic tests of a proposed bounded-width escape. In particular, if $D_u\le D$ along an unbounded set of dates, there must be arbitrarily large positive $x$ satisfying (12), (17) and
$$
                      B^j1(x_j)\le C D A_j
                    \quad\text{for all } j\ge0                    \tag{19}
$$
for an absolute constant $C$, by moving to the corresponding future minima.

Suppose a later odd run starting at $x_j$ ends with the pair of parity letters $01$, so the additional branch $3x_j+2$ joins. Its full price from date $t$, normalized by $b_t$, is
$$
                 \frac{B^j1(3x_j+2)}{3 A_j}.                     \tag{20}
$$
This is disjoint from the price already reaching $x_j$ at $j$. Charges for successive such runs are disjoint when each new run starts after the previous two-letter join. But (20) carries the factor $1/A_j$. The lower bound (3) alone therefore permits a convergent sum on a fast-growing trajectory. It does not justify repeating a **fixed** multiplicative gain of $4/3$ indefinitely.

For the additional arithmetic consequence at sparse switches see [the quantitative jump theorem](sparse-boundary.md). Its [finite replay](phase_packets.py) covers both pages. The first- and second-switch prices use only integer recursion and distinct positive ancestors. See also the [handoff](handoffs/phase-packets.json).
