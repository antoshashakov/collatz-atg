# Test only one time and one small band of output integers

**Paper theorem for boundedness.** No cap choice, cycle list or exit-time computation is needed in this test. Its inputs can be read from a finite set of parity words. The current upper bound is of order $k^{-1/2}$. An improvement by **any factor tending to zero** in this bound on an unbounded sequence would prove the boundedness step. This improvement is open.

[Related exit-time test](../inverse/exit-clock.md) · [Anchor theorem](exit-block.md) · [Integer checks](../checks/snapshot.py) · [Data](../evidence/snapshot.json) · [Handoff](handoffs/snapshot.json)

## 1. The test

Use the positive shortcut $T$, on a uniform pair $X\le n<2X$, $0\le j<N=X/32$ with $X=2^k$. Put

$$
 \gamma=\log_2 3,\qquad \nu=1-\gamma/2,\qquad
 J=\left\lfloor k/\nu\right\rfloor,\qquad s=\lfloor\sqrt k\rfloor.
$$

Equivalently $J$ is the last $i$ with $4^i\le 2^{2k}3^i$. For $M$ a positive integer put

$$
 \mathcal B(k,M)=\{M<y\le4M:\ T^i y\ne y \text{ for }1\le i\le s\},
 \qquad
 P_k(y)=\Pr\{T^J(n+j)=y\}.
$$

The probability includes every overlapping address with its multiplicity. The maximum over an empty set is zero.

* **Upper estimate.** Uniformly in all $M$ and all $y\in\mathcal B(k,M)$,
  $P_k(y)\ll k^{-1/2}$. This is an unconditional estimate on paper, using [Tao's positive majorant](../atg/tao-clock.md) through the stated short-clock comparison.
* **Consequence of one unbounded orbit.** There is a constant $c>0$ such that for every sufficiently large $k$ and **every** sufficiently large $M\le s$,
  $\max_{y\in\mathcal B(k,M)}P_k(y)\ge c k^{-1/2}$. In fact on one escaping orbit every triple of successive vertices through $C\sqrt k$ has a vertex of mass at least $c_C/\sqrt k$ at the **same clock** $J$, for each fixed $C$.

Consequently it suffices to prove

$$
 \boxed{\quad \max_{y\in\mathcal B(k,M)}P_k(y)=o(k^{-1/2})
     \quad\text{along some } k\to\infty,\quad M\to\infty,\quad M\le\sqrt k.\quad} \tag{1}
$$

The band can grow as slowly as desired. One can also restrict $P_k$ throughout to paths on which the vertices through time $J$ are pairwise distinct. All paths used for the lower bound reach an escaping anchor, so this restriction discards none of them. The no-return test still applies. Removing that test without adding another condition may include large contributions from cycles.

**Gain when the path stays high.** The [minimum-restricted bound](../rigidity/guarded-snapshot.md) improves the estimate to $O_\epsilon(k^{-1/2}B^{-0.05004447+\epsilon})$ on paths with every state through $J$ at least $B$. This removes that contribution for every growing cutoff. It leaves precisely the possible passage through a fixed low origin.

The [Lean result](../lean/ATG/ExitMass.lean) concerns actual first exits in blocks. The only extra conclusion from that formalization used here is the controlled-clock anchor in §4. The scalar comparison, walk estimates and the passage to (1) are on paper. For related work see the [fixed-clock paired test](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d567952f7e) and the [central parity test](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1fbb83c62a). The observable here is the **largest individual probability in a freely chosen small band**, on a single trajectory with no second arm.

## 2. A substitution rule which retains the time

Fix $0<A<B$ and let $D_t(u;y)$ be the mean of $\mathbf1_{\{T^t x=y\}}$ on integer $x\in[A2^u,B2^u)$. For any $P>0$, uniformly in $t\ge u/2$ and $y\ge1$,

$$
 D_t(u;y)=\tfrac12 D_{t-1}(u-1;y)+\tfrac12D_{t-1}(u+\gamma-1;y)+O_{A,B,P}(u^{-P}).
 \tag{2}
$$

We only need large positive $u$. For **fixed** $y=a$ and large $u$, (2) holds for all $t\ge1$. For the remaining $t<u/2$ every output on either side is at least $A2^{u-t}$, since $Tz\ge z/2$.

For (2), split by parity. The even half gives the first mean up to endpoints. The odd images are $3z+2$ on $z$ in an interval of length comparable to $2^u$. We compare their indicator mean to the full-interval mean by the [one-extra-trit comparison](../rigidity/local-transport.md#2-a-uniform-local-mean-identity), retaining the exact time. Compare each of the offsets $c=0,1,2$ to 2 by following the two progressions until the same number $\lfloor u/16\rfloor+1$ of odd steps has occurred. Truncate the clock at $\lfloor u/3\rfloor$. A geometric tail and rounding the initial low residues cost exponentially little. On the remaining words the [joint estimate with the clock](../atg/tao-clock.md) makes the two terminal residues and clock agree in a coupling outside mass $O_P(u^{-P})$. Indeed the offset translates only the last trit once the clock is given. Translating the unread quotient by a bounded integer matches the actual endpoints up to exponentially small mass. The common clock is at most $t-1$, so the two *remaining* iterations give the same test. Averaging the offsets gives the second mean in (2). This uses [Tao, Proposition 7.3, (7.10)](https://arxiv.org/pdf/1909.03562v7#page=35) through its positive majorant, and no multi-orbit conjecture.

## 3. Constructive upper bound

The full Hankel mass is bounded by an absolute constant times $D_J(k;y)$ on $[X,3X)$, since no integer occurs more than $N$ times. For each integer $q$ from $\lfloor k/4\rfloor$ through $\lfloor k/4\rfloor+s$, iterate (2) for $q$ steps. All scales are comparable to $k$ and all remaining times exceed half the current scale. Thus

$$
 D_J(k;y)=\mathbb E D_{J-q}(k-q+\gamma H_q;y)+O(k^{-2}),
 \qquad H_q\sim\operatorname{Bin}(q,1/2).
$$

The following envelope simultaneously bounds the coefficient of each integer $x$ in the right-hand average for every one of these $q$. Put $\bar u=k-\nu\lfloor k/4\rfloor$.

$$
 w_q(x)\ \le\ \frac{C}{x\sqrt k}
      \exp\!\left(-c\frac{(\log_2 x-\bar u)^2}{k}\right).
 \tag{3}
$$

Indeed only boundedly many $h$ admit $x\in[2^{k-q+\gamma h},3\cdot2^{k-q+\gamma h})$. The conditional mass per point is $O(1/x)$. By the binomial ratio to the mode and the elementary central binomial bound, the atom at $h$ is $O(k^{-1/2}\exp(-c(h-q/2)^2/k))$. The change of its center in log size is $O(\sqrt k)$ over the whole range of $q$. This gives (3) by adjusting the constants. The sum of the envelope over $x$ is bounded, by grouping in dyadic octaves.

For each $x$ the equalities $T^{J-q}x=y$ can hold at **most once** in this range of $q$, since otherwise $y$ returns in at most $s$ steps. Sum the displayed mean identity over $q$, use (3) and divide by $s+1$. This proves the upper. More generally if a set of targets has at most one visit along every stretch of $s+1$ consecutive iterates of any orbit, its entire probability has this same upper bound. Apply the coupling in (2) to the indicator of the set to keep the constants independent of its size.


## 4. A lower bound at one time if an orbit escapes

Assume an unbounded positive orbit exists. By [the sheltered anchor theorem](exit-block.md#2-what-the-positive-predecessor-argument-has-to-supply) there are a fixed positive integer $a$ with unbounded orbit and $\delta>0$ with the following property. For every sufficiently large multiple $v_0$ of 40 at least $\delta 2^{v_0}$ positive starts $z\le2^{v_0}$ hit $a$ in at most $26v_0$ steps. Their paths do not repeat. Discard $z<\delta 2^{v_0}/2$ and subdivide the log sizes of those left into a bounded number of intervals of length $1/64$. There is one interval $[v-1/64,v]$ with $v=v_0-O_\delta(1)$ containing at least $\delta'2^v$ retained starts, for a fixed $\delta'>0$. Partition these starts into $E_w$ by their exact time $w$ to $a$.

Take $v_0=40\lfloor k^{1/5}\rfloor$, $A=9/8$, $B=15/8$ and $b=v-1/5$. Starting from $D_{J-r}(k;a)$, iterate (2) down the tree of the independent walk

$$
 U_i=k-i+\gamma H_i,\qquad H_i=\sum_{j=1}^i\xi_j,
 \qquad \Pr(\xi_j=0)=\Pr(\xi_j=1)=1/2 .
$$

Stop at the first $U_i\le b$ or at $i=J-r$, whichever comes first. The sum of all weighted errors is $O(kv^{-12})=o(k^{-1/2})$ since the weights on expanding nodes at any one depth sum to at most one. We may drop any terminal nodes in a lower bound. We retain first crossings at

$$
 i=J-r-w,\qquad u=U_i\in[v-9/10,v-1/5]. \tag{4}
$$

Their interval $[A2^u,B2^u)$ contains every $z$ in the cluster, since $\log_2(9/8)<1/5-1/64$ and $\log_2(15/8)>9/10$. The terminal mean is at least $c\,2^{-v}|E_w|$.

Fix any three consecutive nonnegative $r$ up to $C\sqrt k$. For each $w$ **at least one** of the three admits an integer $h$ with $k-i+\gamma h$ in (4). Indeed, the three phases modulo $\gamma$ differ by 1, so the largest gap is $\gamma-1<7/10$. For this choice, $i=k/\nu+O_C(\sqrt k)$ and $h=i/2+O_C(\sqrt k)$. The binomial probability of $H_i=h$ is at least $c_C/\sqrt k$ by Stirling's estimates. It remains to verify that requiring a first crossing costs only a constant factor.

**First passage.** Conditional on $H_i=h$, read the drops $1-\gamma\xi_j$ backwards. Require the first reversed drop to be $+1$, an event of probability $(i-h)/i$ tending to $1/2$. The remaining $l=i-1$ drops are uniformly permuted and have positive sum $D=k-u-1\asymp i$. Each drop is at most 1. A proportion at least $\lfloor D\rfloor/l$ of the cyclic shifts of any such sequence have strictly positive partial sums. To see this, let $S_0,\ldots,S_l$ be the prefix sums, $m=\min S_j$. Each position $d<l$ with $S_d<\min_{e>d}S_e$ and $S_d<m+D$ works, including on wrapping around. The levels of these strict suffix minima, including the terminal position for counting, rise from $m$ to $D$ in steps at most 1, since the next suffix minimum is at most $S_{d+1}$. This proves the count. Rotation preserves the conditional law. The full reversed partial sums are then at least 1, so every earlier level exceeds $b$ because $u\ge b-7/10$.

**Summation.** For each $w$ choose one good $r$ from the triple. For a common $r$, the first crossings for different $w$ are disjoint as they occur at distinct times. Hence

$$
 \sum_{r\text{ in the triple}} D_{J-r}(k;a)
 \ge \frac{c_C}{\sqrt k}\,2^{-v}\sum_w |E_w|-o(k^{-1/2})
 \gg_{a,C} k^{-1/2}.
$$

Every $x$ in this inner interval has multiplicity $N$ in the matrix. A hit at time $J-r$ gives $T^J x=T^r a$. This proves the claimed lower bound at clock $J$ for at least one member of each triple. The argument also works if $J$ changes by $O(\sqrt k)$, with the constant allowed to depend on the size of that change in units of $\sqrt k$.

## 5. Crossing the chosen band

Let $r_0$ be the first index with $T^{r_0}a>5M/2$. It exists, is at least two for large $M$, and is at most $5M/2$ by distinctness of the preceding positive integers. Since $Tz+1\le 3(z+1)/2$, **all three** indices $r_0-2,r_0-1,r_0$ lie in the band for large $M$. None can return in any positive number of steps. Apply §4 with $C=3$. This proves the second assertion and hence (1).

The implication uses precisely one escaping component. In particular a bound averaged over the $3M$ targets could lose the very triple needed in §5. A successful upper bound could also identify just **one triple of low masses on each candidate escaping path**, even when the maximum over the whole band is uncontrolled.

## 6. Exact checks

Run `python checks/snapshot.py --check`. It compares all $XN$ pairs directly to the weighted count in four small cases, reproduces 20 tables and verifies 139 three-time selections in an exact first-passage recursion with $v=8$. At $k=18$, $J=86$, $s=M=4$, the largest accepted counts out of $2,147,483,648$ are as follows.

| Odd rule | Count | Output |
|---|---:|---:|
| $+1$ | 27,418,624 | 5 |
| $-1$ | 10,199,040 | 16 |
| $+5$ | 10,248,192 | 7 |
| [Planted increasing ray](exit-block.md#4-arithmetic-controls) | 13,123,584 | 5 |

The wider bands in the data file test the counting code outside the range of §5. A fixed longer cycle can pass the return test at these small $k$. The planted control has an actual unbounded trajectory and still has a smaller peak in this table than the original map. None of these finite values decides (1).
