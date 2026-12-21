# Separated even steps pass a strict all-clock comparison

**Paper result for boundedness.** The countertest here uses arbitrary positive competitors, without a limit on their runtime. A whole language of words can beat all of them by a factor of at least $9/8$. This remains true on ordinary positive integer shells for each prescribed word up to a stated horizon. A proof of boundedness still needs information that couples the same starting integer to arbitrarily late dates.

[Exact replay](checks/sparse_winners.py) · [Certificate](evidence/sparse_winners.json) · [Structured report](handoffs/sparse-winners.json)

## 1. The result

Write $T(2u)=u,\ T(2u+1)=3u+2$. The gain of a path of $t$ steps with $h$ odd departures is $A=3^h/2^t$. Its word lists the departure parities. A rival is a different path ending at the same integer, with any positive starting integer. Length zero is allowed. Fix
$$
 u_0=8/9.
$$
Call a nonempty word separated if it starts with 1, its second letter when present is 1, and it has no factor $00$ or $010$. Equivalently there are at least two ones before the first zero and between successive zeroes. Final cuts are arbitrary.

For **every** separated word $w$ the following statements hold.

* On every positive realization, all rivals with at most $h$ odd departures have gain at most $u_0 A$. So do all rivals of duration at most $t$. The factor is sharp at $110$, with its empty rival.
* In the simultaneous ternary test there is **one set** of starting addresses in $1+3\mathbb Z_3$ working for **all** separated words, of conditional Haar measure at least $9859/245760>1/25$. At any such address the same bound holds for every rival. The formal address $1$ also works explicitly.
* For each prescribed $w$ of length $t\le 0.03K$, among the $2^{K-t}$ positive integers in $[2^K,2^{K+1})$ realizing $w$, at least a fraction $1/75$ satisfy the bound for **all** rivals, for all sufficiently large $K$ uniformly in $w$. They can all be required to be $1\bmod3$. In particular every prefix of $w$ satisfies the bound there.

In the ternary test only the starting trits are prescribed, independently of the parity word. To test a finite rival one can take any positive lift realizing the binary word and enough starting trits for the inverse divisions by three. Equivalently evaluate those divisions in $\mathbb Z_3$. The second statement makes no assertion that one ordinary integer realizes all the required bits and trits for even a single infinite word.

### Context

The comparison is [the canonical test of n-b11471413a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b11471413a). [n-8dd3ee37a2](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8dd3ee37a2) constructs formal winners at address $1$ with the $i$th zero preceded by a run of at least $4i(3i+1)$ ones. [n-28c7da5f4f, `1,6](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-28c7da5f4f) counts winners in type classes and supplies the ordinary-shell packing argument. See also [n-9e5f88eb87](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e5f88eb87) for other populations at longer horizons and [n-43e60a6cc3](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-43e60a6cc3) for the separated phase recurrence. The emphasis here is the deterministic per-word bound, the strict uniform gap and the common positive-measure set of addresses. For a complementary argument on an actual infinite tail see [the orbit barrier](../atg/orbit-barrier.md).

## 2. A comparison of two paths from their common endpoint

Group each odd departure with all subsequent even departures up to the next odd or the endpoint. Read these gap lengths backwards as $e_1,\ldots,e_h$. Each gap is 1 or 2, there are no consecutive 2s and $e_h=1$. A rival has reverse gaps $f_i\ge1$, then possibly some extra initial even steps. Apply the calculations below through the smaller of the odd counts.

Let $z,z'$ be the two states after equal numbers of reverse gaps and write
$$
 z'=2^Lz+c,\qquad (L,c)=(0,0)\quad\text{initially}.
$$
The reverse update is $z\mapsto(2^e z-1)/3$. Thus
$$
 L'=L+f-e,\qquad c'=\frac{2^f c+2^{L'}-1}{3}.                    \tag{1}
$$
We claim the following invariants after each paired step:
$$
 \begin{gathered}
 L\ge0,\quad c\in\mathbb Z_{\ge0},\quad
 L=0\ \Longrightarrow\ c=0,\quad L>0\ \Longrightarrow\ c\text{ odd},\\
 D=\frac{c+1}{2^L}<5\quad\text{after } e=1,\qquad
 D<7\quad\text{after } e=2.                                      \tag{2}
 \end{gathered}
$$

Indeed a first $L'<0$ would require $L=0$ and $f=1,e=2$. But then $z'=z$, and only one parity of gap is legal at the same target modulo 3. For nonnegative $L'$ integrality follows by (1) and the integer states. The paired predecessors are odd, so $c'$ is odd for $L'>0$ and even for $L'=0$. Nonnegativity is immediate. Moreover
$$
 D'=\frac{2^eD+1+(2-2^f)2^{-L'}}3.
$$
The previous $D$ is less than 7, and less than 5 before $e=2$, with initial value 1. This gives both strict bounds.

It remains to rule out $L'=0,c'>0$. Here $2^f c=3c'$ and $L=e-f$. If $L=0$ the claim follows from the previous step. Otherwise $e=2,f=1,L=1$. Since $c$ is odd and $c'$ is positive even and less than 6, this forces $c'=2,c=3$. The state $(1,3)$ just before this step must have been produced by $e=1$. By (1) that would require $2^f c_{\rm old}=8$, $L_{\rm old}=2-f\ge0$. For $f=1$ this gives an even $c_{\rm old}$ at positive lag and for $f=2$ a positive $c_{\rm old}$ at zero lag. Both contradict the induction. This proves (2).

If the rival has fewer than $h$ odds, the paired suffix gains are in ratio $2^{-L}\le1$. The original unpaired prefix has gain at least $9/8$, since every nonempty prefix of length $m$ has at least $\lceil2m/3\rceil$ ones. The rival's remaining halvings only decrease its gain. In case of equal odd counts, a positive $L$ costs a factor at least two. At $L=0$ the paired paths coincide, by $c=0$ and determinism, leaving only possible extra initial halvings. A rival with more than $h$ odds must take strictly longer, again by $L\ge0$. This proves the first assertion.

For any remaining rival, let $x$ start $w$. The first $h$ reverse gaps of the rival now end at the positive odd integer
$$
 y=2^Lx+c,\qquad 0\le c,\qquad c+1<5\cdot 2^L.                    \tag{3}
$$
To violate the proposed bound, **some nonempty extra reverse word of odd gaps at $y$ must have gain greater than $u_0 2^L$**. Initial forward halvings can be dropped. The condition in (3) is uniform over every separated word.

## 3. The two trit tests

First use $x=1$ in (3) as a **formal** address, keeping the given parity word. Any nonempty extra reverse word legal in trits here is a genuine positive inverse word from the positive integer $2^L+c$. Its odd starting integer $a$ in forward order would have to satisfy
$$
 a<\frac{2^L+c}{u_0 2^L}<\frac{6}{u_0}<7
$$
since the additive term in every odd step is positive. Thus $a=1,3,5$. If $L=0$ the target is 1 and the gain of a nonempty odd-gap path to 1 from these starts is at most $3/4$. For $L>0$ the target is odd and at least 3. The only possible such passage is $3\to5$ with gain $3/2<2u_0$. This proves the explicit-address assertion.

For a quantitative measure estimate we need only the following finite enclosure of the offsets for $L\le4$ at the end of the pairing:
$$
\begin{array}{c|c}
 L&\text{allowed }c\\\hline
 0&0\\
 1&1\\
 2&1\\
 3&5\\
 4&5,17,23
\end{array}                                                       \tag{4}
$$
Here is the entire finite procedure for checking the enclosure. Start with $(e,L,c)=(1,L,c)$ for every positive odd $c<5\cdot2^L-1$. Given a state $(e,H,C)$ form $b=3C+1-2^H$. If $b=0$ accept the root. This corresponds to a predecessor with lag and offset both zero. If $b<0$ stop this branch. Otherwise the old offset must be odd, so $f=v_2(b)$, $c=b/2^f$ and $L=H+e-f$ are forced. Require $f\ge1$, $L>0$. Try both previous letters $E=1,2$, forbidding $E=e=2$ and retaining only $(E,L,c)$ satisfying (2). Visit each distinct state just once per root and reject if the list empties. The [exact verifier](checks/sparse_winners.py) applies this search with an assertion on the visited set size, with no lag cutoff. A route back to the initial state cannot be lost by the test.

Now take $x$ Haar-uniform on $1+3\mathbb Z_3$. Each $y$ in (3) is uniform on its corresponding trit class, say $y\equiv r\bmod3$. For a nonempty word $f_1,\ldots,f_j$ of extra gaps, legality uses one residue modulo $3^j$, necessarily with $2^{f_1}r\equiv1\bmod3$. Given $r$, its probability is therefore $3^{1-j}$ if the first gap is permitted, zero otherwise.

Stop each branch at the **first nonempty** word of gain $A_f>u_0 2^L$. The expected sum of $A_f^2$ over legal stopped words is at most
$$
 b_r=\sum_{f\ge1:\ 2^f r\equiv1\bmod3}(3/2^f)^2,\qquad
 (b_0,b_1,b_2)=(0,3/5,12/5).                                  \tag{5}
$$
Indeed after the first gap each additional edge has weight $3/4^f$, summing to 1 over $f\ge1$. This argument is just the mass bound for a prefix-free set. The events at different offsets need not be independent.

Summing $4^{-L}b_r$ over (4) gives $3/5+0+3/20+3/320+0=243/320$. For larger $L$, allow every positive odd $c$ in (3). There are $5\cdot2^{L-1}-1$ possibilities. The weights $b_r$ repeat in threes with mean 1 and excess at most $7/5$ on a final incomplete triple. Thus the total including the tail is at most
$$
 R=\frac{243}{320}+\sum_{L\ge5}4^{-L}(5\cdot2^{L-1}+1)
   =\frac{3521}{3840}.
$$
At $L=0,c=0$ the extra gaps $(2,1)$ in that reverse order have probability $1/3$. Their first gain is $3/4$, then $9/8$. On this event the corresponding stopped word uses $(9/8)^2$ in the expectation, an excess over the cost $u_0^2$ of merely counting one word. Hence
$$
 \Pr(\text{some failure})\le
 \frac{R-((9/8)^2-u_0^2)/3}{u_0^2}
 =\frac{235901}{245760}.
$$
This gives the simultaneous measure bound. The failure tested here includes a larger union than failures on any particular word.

## 4. Ordinary positive integers with unbounded rival clocks

This part adapts [n-28c7da5f4f, §6](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-28c7da5f4f). The strict gap requires considering the **best different path**, which can have smaller gain than the original. We spell out the resulting prefix exception.

Use binary logarithms and set
$$
 \gamma=\log_2 3,\quad \delta=1/200,\quad
 a_*=\lfloor (K-t-\delta K)/\gamma\rfloor,\qquad M=K+\gamma h-t.
$$
The $2^{K-t}$ starts of a prescribed word form an arithmetic progression of stride $2^t$ by the parity bijection. A test allowing at most $a_*$ extra odd gaps in (3) uses only the initial trits through $a_*$. Even allowing all offsets and unbounded individual gaps, the union is still a set of residue classes at this fixed trit depth. Its passing proportion with initial residue 1 modulo 3 is at least
$$
 \frac{9859}{3\cdot245760}-O(3^{a_*}2^{t-K})
 \ge \frac{9859}{737280}-O(2^{-\delta K}).
$$
The constant here is strictly above $1/75$.

For each such start $x$ the terminal integer $Y$ satisfies $Y\ll 2^M$. Indeed if $p_i$ counts prior odds, the expression
$$
 Y=A\left(x+\frac13\sum_{\substack{i<t\\\text{odd at }i}}2^i3^{-p_i}\right)
$$
has bounded correction, by $p_i\ge2i/3$. The map $x\mapsto Y$ is injective on this progression. If a rival still violates the bound, choose a highest-gain different path to $Y$, with starting point $a$, duration $v$ and $h+j$ odds. We have $j>a_*$. A maximum exists, since any violating start satisfies $a<Y/(u_0 A)\ll2^K$ and any repeated visit from that start includes a cycle of gain strictly below 1 by the positive additive term. Moreover
$$
 a\le Y2^v3^{-h-j}\ll 2^{v+\delta K}.
$$

Every nonempty prefix of this rival has gain at least 1 **except possibly** the prefix of length $v-t$. Otherwise deleting a smaller-gain prefix would improve the rival. The only forbidden deletion is one leaving the original path itself. Take $k=\min(v,K)$, reducing $k$ by one if $k=v-t$. The first $k$ parities therefore contain at least $k/\gamma$ odds. There are at most $2^{0.951k}$ choices by the binomial entropy bound, since $0.63<1/\gamma$ and $H_2(0.63)<0.951$. For each choice the two bounds on $a$ and the parity bijection leave $O(2^{\delta K})$ starts. Summing over $k$, the total set of possible seeds $a$ has size
$$
 N\ll(K+1)2^{0.956K}.                                           \tag{6}
$$
This sums over possible prefix lengths, without any upper bound on $v$.

For completeness let $B(m)$ count distinct integers below $2^m$ in the union of the forward trajectories of the $N$ seeds. Expose one trajectory at a time to first repeat or contact with an already exposed path. The result is a union of at most $N$ disjoint simple lists, possibly infinite. Discard the last $l=\lceil m\rceil$ sites of each finite list. On the rest $T^l$ is injective. At most $2^{0.951 l}$ of the inputs below $2^m$ have more than $0.63l$ odd departures through this clock. For all others the affine formula bounds the output by $3^{0.63l}+(3/2)^l$. Therefore
$$
 B(m)\le lN+2^{0.951l}+B(0.63\gamma m+O(1)).
$$
Since $0.63\gamma<1$, iteration gives $B(m)\ll (1+m)N+2^{0.951m}$ for $m\ge1$. For example, stop at a large fixed threshold above which the new argument is at most a fixed fraction of the old one. The finitely many small states are absorbed in the bound.

Take $m=M+O(1)$. For $t\le0.03K$,
$$
 0.951M\le 0.951(1+0.586\cdot0.03)K < 0.97K\le K-t.
$$
Thus (6) and the packing bound remove an exponentially small fraction of the tested starts, since the $Y$ are distinct. The claimed fraction follows. Appending the original suffix to a distinct rival on any prefix preserves both distinctness and the relative gain. This proves the simultaneous assertion for prefixes.

### Weighted comparison at the actual caller

For any fixed $0\le\eta<1$, let a path from $z$ have price
$$
 \text{gain}\cdot K(z)\Big/\prod_i D(T^i z),\qquad
 k_1z^\eta\le K(z)\le k_2z^\eta,\qquad D\ge1.
$$
Suppose $\prod D\le k_3$ on the prescribed separated path. If
$$
               (k_2/k_1) k_3 < (9/8)^{1-\eta},                    \tag{7}
$$
all of the ordinary passers above still strictly beat every distinct arrival at every nonempty prefix, for sufficiently large $K$ in the shell notation. Indeed at a common endpoint, writing the rival gain as $r$ times the original one gives $z/x\le (1+O(1/x))/r$ by the bounded correction proved above. The relative price is at most $(k_2/k_1)k_3r^{1-\eta}(1+O(1/x))$. Use $r\le8/9$. This argument includes all competitors within any cap containing the prescribed path. There is no control here when the left side of (7) is allowed to be arbitrarily large.

## 5. The surviving boundedness question

In the [finite winner bound](../atg/maximal-arrivals.md), a cofinal lower bound tending to infinity on all winning starting integers controls the whole exit matrix and implies **noDivergentOrbit**. A separated path of positive integers would grow at least by $(9/8)^{\lfloor t/3\rfloor}$. For a given start on such a path, attacking it by a better or comparable arrival must use the additional odds of §2. Already at a finite prefix, these force an actual ordinary positive origin below $(x+5)/u_0$ via (3), regardless of the date at which the rival joins. Any argument using (5) in the other direction would have to force an inverse word on those particular integers $2^Lx+c$. The same trit choices can avoid every such word in the formal problem. Thus neither finite comparisons, including the small changes (7), nor a count averaged over independent addresses excludes the remaining positive orbit. The shell result does not extend to a length tending to infinity for one fixed integer. Other phase languages would also have to be controlled.

**Checks.** Run `python -B rigidity/checks/sparse_winners.py --check` from the repository root. The finite graph in §3 has 71 positive-lag roots. Rejections collectively use 134 nodes and reach lag 6. For $K=14$ the [certificate](evidence/sparse_winners.json) tests 26,080 actual prescribed prefixes through length 10, including lengths beyond the asymptotic theorem's range. Of these 12,976 pass, with 4,821 passing in class 1 modulo 3. The verifier enumerates all possible rivals from the elementary inequality $a<(x+7)/u_0$, checking every such trajectory up to repetition. The only repeats encountered are in $\{1,2\}$, below all tested endpoints. It compares the two largest gains from distinct arrivals at each endpoint. These shell checks are finite examples.

**Controls.** For $3x-1$ the alternative $5\to7\to10$ beats $7\to10$ by a factor $3/2$. For $3x+5$ use $3\to7\to13$. In both cases the positive start $7\equiv1\bmod3$ already admits an odd predecessor, unlike that class for $3x+1$. Planting $1\to7$ under the original law also produces such a rival. The words themselves must satisfy the stated separation. For instance $5\to8\to4$ under the original law has gain $3/4$ and loses to the empty arrival. The controls concern the address and the hypotheses, without claiming every analogue fails.
