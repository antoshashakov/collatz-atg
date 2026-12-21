# A power sum for every finite arrival row

**Boundedness, paper proof.** This estimate compares a genuine positive inverse tree with one best path, allowing a specified change of duration. No equidistribution estimate is needed. In particular at a run of separated even departures the exact-clock inverse row has a uniform exponential tail in the lost odd count. The statement is uniform in the starting integer, in the terminal integer and in the clock.

[Exact checks](orbit_barrier.py) · [Data](orbit-barrier.json) · [Moving barrier](orbit-barrier.md) · [Weighted winners](maximal-arrivals.md)

## 1. The upper

Let $T(2n)=n$ and $T(2n+1)=3n+2$. Use binary logarithms and write $\gamma=\log 3$. For a positive target $Y$ put
$$
 A_j(x)=3^{p_j(x)}2^{-j},\qquad
 M_j(Y)=\max_{T^j x=Y,\ x>0} A_j(x),
$$
where $p_j$ counts odd departures in the first $j$ steps. All the maxima exist, since $2^jY$ reaches the target and each step has at most two inverse branches.

Choose $s=1-u\in(0,1]$, $c>0$ and $\eta>0$ with
$$
            2^{u-c}(1+3^{-c})/2\le1,\qquad c<s\eta.                \tag{1}
$$
Then for every $d\ge0$,
$$
 \boxed{\displaystyle
    \sum_{T^d y=Y,\ y>0} A_d(y)^s
         \ll_{s,c,\eta}
          \left(\max_{0\le i\le d} 2^{\eta i} M_{d-i}(Y)\right)^s .
       }                                                         \tag{2}
$$
For $s=1$ **any** $\eta>0$ works. A useful concrete choice is
$$
 \eta=\log(9/8)/3,\qquad s=909/1000,\qquad
 u=91/1000,\qquad c=513/10000.                                    \tag{3}
$$
Indeed $2^{397/10000}<1.028$, $3^{-513/10000}<0.9453$ and $1.028(1+0.9453)/2<1$. The inequalities are checked by integer powers in the replay.

The estimate is valid for a restricted family of paths. In this version $M_{d-i}$ can be replaced by the greatest gain on a suffix of length $d-i$ among just the paths retained. Thus if all their suffix gains are at most $C 2^{-\eta i}A_d(x)$ for a single reference path from $x$, then
$$
 \sum_{\text{retained }y}\left(\frac{A_d(y)}{A_d(x)}\right)^s
                      \ll_{s,c,\eta} C^s .                       \tag{4}
$$
All estimates hold before taking any cap or infinite-path limit. Costs of nonnegative rows in this note are sums over integer preimages with their multiplicities as initial vertices.

## 2. An elementary bound for the incoming segment

Take $0<\delta<s\eta-c$. Set $\alpha=(1+\delta)/\gamma$, decreasing $\delta$ if necessary to have $\alpha<1$. For $i\ge0$ consider all paths of length $i$ to a fixed positive $z$ for which **every suffix** of length $l$ has at most $\alpha l$ odd steps. We claim
$$
        \sum A_i(y)^s \ll_{\delta,s,c} (i+1)2^{(c+\delta)i}.       \tag{5}
$$
Fix $r=p_i(y)$ and $D=i-\gamma r$. Write $z=A_i(y)y+V$. The additive part is the sum over odd departures of half the gain on the subsequent suffix. Thus $0\le V\ll_\delta 2^{\delta i}$ by a geometric series. All possible $y$ at this $r$ lie in one interval of length $O_\delta(2^{D+\delta i})$. Also $D+\delta i\ge0$.

Let $m=\max(0,\lfloor D\rfloor)$. On each full interval of $2^m$ consecutive integers the first $m$ shortcut parities occur exactly once each. Indeed at length $j$ the two lifts at distance $2^j$ of any one prefix class have images at distance $3^{p_j}$, which is odd. Cover the interval above by $O_\delta(2^{D+\delta i-m})$ full intervals. The first $m\le i$ parities can have at most $r$ ones. In a full interval the resulting fraction is at most
$$
                  3^{cr}\left((1+3^{-c})/2\right)^m
$$
by the negative moment of a fair binomial. For $D\ge0$ the sum at this $r$ is
$$
 \ll_\delta
   2^{D+\delta i}\,2^{-sD}\,3^{cr}
        \left((1+3^{-c})/2\right)^m
 \ll_{s,c,\delta}2^{\delta i}\,2^{cD}3^{cr}
   =2^{(c+\delta)i}.
$$
The second inequality uses $m\ge D-1$ and (1) for $D\ge0$.

For $D<0$ we skip the binomial estimate entirely. Direct interval counting gives $O_\delta(2^{uD+\delta i})\le O_\delta(2^{\delta i})$ for the sum at this $r$, which suffices in all cases. Summing over the $i+1$ possible odd counts proves (5).

## 3. A bounded number of strict suffix starts

Split each path at the last minimum through date $d$ of $p_j(y)-\alpha j$, say at time $i$. The incoming segment obeys the suffix condition in (5). In the remaining $j=d-i$ steps from $z=T^i y$ every nonempty prefix has $p_l(z)>\alpha l$. At fixed gain and duration of this outgoing path,
$$
  0\le\frac Y{A_j(z)}-z
    =\frac13\sum_{\substack{0\le l<j\\T^l z\ {\rm odd}}}
                2^l 3^{-p_l(z)}
    \le \frac{1}{3(1-2^{-\delta})}.
$$
Thus the number of possible integer $z$ is bounded independently of the duration, target and value of the gain. Consecutive distinct gains at this duration differ by factors of at least three. Summing their $s$-powers is bounded by a constant times the largest such gain to power $s$.

For each candidate $z$ apply (5) to all admissible prehistories, and multiply by the $s$-power of the remaining gain. With $M'_{d-i}$ the maximum suffix gain in the retained family, this gives the more detailed estimate
$$
 \sum_{\text{retained }y} A_d(y)^s
   \ll_{s,c,\delta}
     \sum_{i=0}^d(i+1)2^{(c+\delta)i}(M'_{d-i})^s .                \tag{6}
$$
An empty family has both sides zero. Factoring out the maximum in (2) and summing the convergent series proves (2) and (4).

This calculation uses a strict prefix threshold **above** $1/\gamma$. The price of this choice is the allowed $2^{\delta i}$ in (5). Compare the opposite choice of threshold used in [the two-clock estimate](../research/clock-fibres.md) to count much more general visits to a fixed origin.

## 4. What the comparison costs on separated paths

Suppose the reference word starts with two odds and has no $00$ or $010$, with arbitrary terminal truncation. For **every suffix** starting at a positive date the [last crossing argument](orbit-barrier.md#6-a-finite-word-and-the-true-weighted-row) gives
$$
            M_{d-i}(Y)=A_d(x)/A_i(x)\qquad(0\le i\le d).
$$
Also $p_i(x)\ge 2i/3$, so $A_i(x)\ge2^{\eta i}$ for (3). Consequently for $k=p_d(x)-p_d(y)$ and $K\ge0$,
$$
 \boxed{\displaystyle
  \sum_{T^d y=Y} 3^{-0.909k}\ll1,\qquad
  \sum_{\substack{T^d y=Y\\ k\ge K}}\frac{A_d(y)}{A_d(x)}
                          \ll 3^{-0.091K}.
 }                                                               \tag{7}
$$
The input and every inverse path are positive. The same bounds apply at **every suffix** with a constant change, since a block of length $i$ contains at least $2i/3-2/3$ odds. This is an upper on the complete ordinary inverse row, including paths that may have crossed a cap before reaching the endpoint. Deleting them preserves both bounds.

The unrestricted inverse mass at time $d$ is therefore comparable to the gain of the single separated word. An argument that requires a growing ratio on such words would need a condition beyond the word and finite positive realization. This is a limitation for a proposed proof of boundedness.

## 5. The actual moving barrier

At a contact of [the orbit barrier (6)](orbit-barrier.md#3-tightness-at-a-lower-exponential-contact), every retained suffix in its finite sum (3) has gain bounded by $2^{-\eta i}A_d(x)$. Hence (4) proves the uniform **exponential** form
$$
                \sum_{k\ge K}n_a(k)3^{-k}\ll_\eta 3^{-u K}        \tag{8}
$$
by monotone convergence. Here any small fixed $u>0$ satisfying (1) for that $\eta$ is allowed, for example $u=\min(\eta/4,1/4)$ and $c=u$. At $a+j$ the same argument works with $C=b_{a+j}/B_j$ since the subsequent corrected heights are bounded below by $B_j2^{\eta i}$. Taking $s=1$ gives $S_{a+j}^+\ll_\eta 1/B_j$. This supplies an elementary alternative to the asymptotic coupling in the barrier calculation, removing the factor $1+j$ too.

For the full stay matrix [the winner reduction](maximal-arrivals.md) still needs the exclusion of a single bounded origin yielding arbitrarily late exits. Equation (7) bounds all other arrivals relative to that very path. It does not bound the gain of that path by a power smaller than its own. No conclusion of boundedness or Lean certification is claimed.

## Prior comparisons

Mali's local literature query *Collatz weighted arrivals inverse maxima powers trit clocks* returned [n-ce009d92a2](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-ce009d92a2) on a projected inverse graph and [n-32f0f3cdce](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-32f0f3cdce) on a simultaneous partition using an extremal slope cut. A related single-path comparison is [n-b11471413a](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b11471413a). The comparison (2) prices a sum at one target by a duration-adjusted maximum. The cut, parity count and affine correction used in its proof are standard devices in this literature. No priority claim is intended.
