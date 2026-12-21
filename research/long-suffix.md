# Long suffixes of the actual parity words

[Lean implication](../lean/ATG/LongSuffix.lean) · [Complete periods](../lean/ATG/SuffixMoment.lean) · [Clipped moment](../lean/ATG/SuffixTable.lean) · [Replay](../checks/long_suffix.py) · [Integer bounds](../evidence/long-suffix.json) · [Report](handoffs/long-suffix.json)

**Boundedness only.** The campaign server checked the three implications and the complete-period count. The upper bound on the original short interval is open. This test uses no height cap, lower stopping threshold, cycle list, or comparison with a second trajectory.

Principia also accepted the [combined source](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGLongSuffix.lean&raw=1). The [19 declarations](../lean/suffix-receipt.json) cover the complete period and both conditional tests.

## 1. The test

Take $X=2^k,\ N=X/32$ and sample the actual pairs $X\le n<2X$, $0\le j<N$. Put $x=n+j$ and $p_i(x)=\#\{0\le r<i:T^r x\text{ odd}\}$, with $T$ the shortcut. For **one common time** $t\ge28k$ write

$$
 R_i(x)=\frac{3^{p_t(x)-p_i(x)}}{2^{t-i}},\qquad
 U(x)=\max_{0\le i\le27k} R_i(x),\qquad
 S(x)=\sum_{i=0}^{27k}\sqrt{R_i(x)} .
$$

These use just the parity word. The multiplier of an affine branch from date $i$ to date $t$ is $R_i$. One linear scan for the smallest prefix multiplier through $27k$ and the final multiplier gives $U$. The sum can be evaluated by a single backward scan. At $t=28k$ this takes $O(Xk)$ operations on the distinct addresses including the parity updates, with $O(k)$-bit integer comparisons for $U$. For an enclosure of the clipped mean one also specifies the desired absolute precision.

Either of the following **upper** estimates would prove the official boundedness step.

* **Tail.** For each $\epsilon>0$ choose a positive integer $B$ such that for arbitrarily large $k$ and a chosen $t\ge28k$, $\Pr(U>B)\le\epsilon$. In particular it is enough to show tightness of $U$ at $t=28k$.
* **Moment.** For some fixed $C$ and arbitrarily large $k$ at one chosen $t\ge28k$,
  $$
      \boxed{\quad\mathbb E_{n,j}\min\{k,S(n+j)\}\le C.\quad}       \tag{1}
  $$
  Indeed if $U>b^2$ and $k\ge b$, the clipped cost is at least $b$. Choose $b>C/\epsilon$.

Allowing the clock to be chosen is useful but retains all the difficulty of boundedness. If every positive orbit is bounded, then for each fixed $k$ one could wait until every cycle reached by these finitely many addresses has repeated sufficiently many times. On a positive cycle with odd departures, the full multiplicative slope is strictly below one by the strictly positive affine offset. A positive cycle made only of even departures is impossible. All the fixed suffix multipliers therefore tend to zero. **This observation does not construct an upper bound**. The concrete test at $t=28k$ avoids selecting a clock using an unproved orbit property.

## 2. Why one unbounded start would be detected

Use the [sheltered anchor](exit-block.md#2-what-the-positive-predecessor-argument-has-to-supply). Given an unbounded positive trajectory, there is one positive $a$ with unbounded orbit and $\delta>0$ such that for every sufficiently large $u$, at least $\delta Y$ inputs through $Y=2^{40u}$ reach $a$ by time $26\log_2 Y$. Take $u=\lfloor k/40\rfloor$ and lift each input by doubling into $[X,2X)$. At most $k$ doublings are needed, so each lift reaches $a$ at some date $i\le27k$.

For the one fixed start $a$ the [endpoint score](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Collatz/Ledger/MinimumShortcutScore.lean) is bounded above by some $C_a$,

$$
  2^d T^d a/3^{p_d(a)}\le C_a .
$$

An unbounded orbit has a last visit to every bounded set it visits, since no vertex can recur. Thus $3^{p_d(a)}/2^d$ tends to infinity. This is the content of the campaign's `HLScopeScore.small_pull` in reciprocal form. The [proof here](../lean/ATG/LongSuffix.lean) uses the earlier endpoint and last-visit lemmas directly, so that the entire replay works against the public pinned checkout.

For every fixed $B$, take $k$ sufficiently large. At each selected lift, $t-i\ge k$ and $R_i>B$ for **every** $t\ge28k$. By [the relative count](../lean/ATG/RelativeError.lean) the repetitions of the lifts and the low cell weights at the edge still leave a positive fraction of all $XN$ cells. That fraction is independent of $B$. This contradicts the tail test, hence also (1). No estimate for the rate at which the escaping orbit tends to infinity is used.

## 3. A quantitative bound on complete periods

Put $\lambda=(1+\sqrt3)/(2\sqrt2)<1$. On one full set of representatives through $2^t$ the following identities and bound hold in Lean,

$$
 \frac1{2^t}\sum_{x=1}^{2^t}\sqrt{R_i(x)}=\lambda^{t-i},
 \qquad
 \frac1{2^t}\sum_{x=1}^{2^t}S(x)
 \le(27k+1)\lambda^{t-27k}.                                  \tag{2}
$$

Indeed $x$ and $x+2^{t-1}$ have identical histories through $t-1$ departures. The two states at time $t-1$ differ by an odd power of three or by one. The two choices for the last bit multiply the square-root score by $1/\sqrt 2$ and $\sqrt{3/2}$. This is exact counting. It does not need a randomness premise.

In fact summing the geometric series in (2) saves the prefactor $27k+1$ at a cost of $1/(1-\lambda)$. For the specified $t=28k$ the complete-period upper is $O(X^{-\alpha})$ where $\alpha=-\log_2\lambda=0.0500\ldots$. Thus (1) would still follow if restriction to the actual matrix inflated this **upper bound** by $O(X^\alpha)$. Bounding by the total unnormalized mass of the complete period instead incurs $2^{27k}=X^{27}$.

**Where the bound does transfer.** For any $0\le i\le r\le t$, use the same formula for $R_i$ with that terminal time. If $k+2\le t$ then all matrix addresses are in the first period with multiplicity at most $N$. A direct consequence of (2) on the **actual** interval is
$$
 \mathbb E_{n,j}\sum_{i=0}^r\sqrt{R_i(n+j)}
 \ \le\ \frac{2^{t-k}\lambda^{t-r}}{1-\lambda}.               \tag{3}
$$
For instance at $t=\lfloor1.02k\rfloor$ and $r=\lfloor k/2\rfloor$ this is $O(2^{-0.005k})$. This controls early segments on the real data. It gives no such estimate for a segment beginning after a visit to the fixed small anchor. Reapplying (2) to whatever starting values are present then would assume uniform residues for a very different input distribution.

## 4. Controls

Run `python checks/long_suffix.py --check`. Integer square roots at precision $2^{-42}$ bound each summand from both sides before clipping and summing. The thresholds for $U$ use exact integers. The script also checks 287 entries in the full-period binomial histograms, a direct loop over the cells at $k=8$, and an independent backward product. At $k=14$, $t=392$ and $XN=8{,}388{,}608$ it gives the following enclosures, rounded outwards.

| Odd rule | Clipped mean | Number with $U>1$ | Number with $U>64$ |
|---|---:|---:|---:|
| $+1$ | $[5.35318,5.35319]$ | 0 | 0 |
| $-1$ | $14$ | 8,388,608 | 5,525,159 |
| $+5$ | $[10.39943,10.39944]$ | 3,433,005 | 0 |
| [Planted ray](exit-block.md#4-arithmetic-controls) | $[13.46143,13.46144]$ | 7,868,178 | 7,868,178 |

For $3x-1$, the fixed point at 1 has multiplier $3/2$ and the offset is negative. Thus high scores can arise from a bounded component under a different rule. The planted model changes some odd edges and the table uses their parity with the nominal factor 3, as a diagnostic. Neither small values on $+1$ nor the response to these controls proves any uniform bound.

For comparison, [the central histogram](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8ff1eb5a2d) studies the total odd count around the descent time. The [single-time estimate](snapshot.md) above concerns an output in a small band. Here the statistic depends on a **long final portion** of the word and allows any late terminal time. It counts no precise outputs and imposes no return filter.
