# A compulsory increase of phase mass at a sparse even departure

**Boundedness. Paper result.** The comparison here is on every start in one escaping component, retaining exact time and exact odd count. It excludes a joint thin and slowly varying case at the maximal exponential edge. It does not rule out exponential growth in general.

Use the [two clocks and notation of the phase estimate](phase-packets.md). For clarity, $h$ is measured in **shortcut steps**, $p$ in odd departures, $G_t$ is the whole first occupied cell, $P_t$ its least odd count, and
$$
 b_t=\theta\,3^{P_t}2^{-t},\quad
 \mu_t=\min_{u\ge t} b_u,\quad
 \epsilon_t=P_{t+1}-P_t\in\{0,1\},\quad
 S_t=\sum_{h(x)=t}W(x)/x,\quad
 D_t=m_t S_t,\qquad m_t=\min_{h(x)\ge t}x.
$$
Thus $b_t$ is a corrected height for the current layer and $\mu_t$ is the lower envelope of all future layers. We use [the phase bounds (2), (4), (5), (7)](phase-packets.md), including $S_t\to0$, $\mu_t/m_t\to1$ and $D_t\gg1$. The ratio $\mu_t/m_t$ follows by applying (5) to a site of actual height $m_t$.

## 1. Result

Consider dates $t\to\infty$ with
$$
 \epsilon_t=0,\qquad
 \epsilon_{t+1}=\cdots=\epsilon_{t+R}=1,\qquad
 R\to\infty,\qquad b_{t+1}S_{t+1}=O(1).
                                                                    \tag{1}
$$
There is an absolute $\delta>0$ such that
$$
           \liminf b_{t+1}(S_{t+1}-S_t)\ge\delta .               \tag{2}
$$
In particular these switches force a **relative increase**, even though the phase mass tends to zero. A more precise formula is given below. There is no condition on the word after the length-$R$ run.

If $D_t$ is bounded and $\lim_{t\to\infty}P_t/t=1$, then there are infinitely many such switches with $\mu_t=\mu_{t+1}=b_{t+1}$. Hence
$$
             \limsup_{t\to\infty}(D_{t+1}-D_t)\ge\delta .        \tag{3}
$$
In particular a convergent finite $D_t$, or even a bounded one with vanishing positive increments, is incompatible with that growth rate of the bottom. The rate concerns the **minimum occupied odd count** at each time. The count on a chosen reference orbit can be larger.

## 2. Only a finite negative basin occurs in any fixed cell

Put $a=t+1$ and $b=b_a$. All sites at phase $a$, odd clock $P_a+k$ have corrected height $3^k b$. The cell $G_a$ is a singleton $\{z\}$ for large $R$. Indeed each member must take $R$ successive odd steps by definition of $P_{a+i}$. All are $-1\bmod 2^R$, and their interval has bounded length by [the width estimate](phase-packets.md#3-packing-all-later-phases) and (1). In particular $z+1=b+O(1)$ and $2^R\mid z+1$.

Write $\mathcal V$ for the positive integers $v$ eventually reaching $1$ under the negative law $T_-(v)=v/2$ on evens, $(3v-1)/2$ on odds. For such a $v$, let $e(v)$ be the total number of even departures, finite since 1 is fixed. Then
$$
 c_i=\#\{v\in\mathcal V:e(v)=i\}\le2^i,\qquad c_0=1,\qquad
 F=\sum_{i\ge0}c_i3^{-i}<2.                                    \tag{4}
$$
An odd step never decreases a positive integer for this law, so $v\le2^{e(v)}$. An odd departure strictly increases it unless $v=1$. This proves the count bound. To check the strict upper on $F$, candidates of index $i$ have $v\le2^i$. Discard a candidate as soon as its current value exceeds $2^{i-j}$ after $j$ even departures. Until reaching 1 or being discarded, the remaining set is finite and a repeated state outside 1 can be rejected. Use the exact finite counts below and a tail $\sum_{i>I}(2/3)^i$.

For $I=10$ the counts in order are
$$
       1,\ 1,\ 2,\ 2,\ 3,\ 4,\ 6,\ 8,\ 13,\ 20,\ 30,
       \qquad F\le102344/59049<26/15 .                            \tag{5}
$$
Equivalently $F=\lim_i(2/3)^i B^i1(-1)$ with the trit transfer $B$ of the phase estimate. The summands of the finite row are exactly the distinct negative integer antecedents of $-1$ in $i$ steps, each with normalized weight $3^{-e(v)}$. Indeed the even and permitted odd predecessors of a negative integer are negative. The sets increase because $-1$ is fixed. This gives a second interpretation of the constant.

For each nonnegative $j$, mark it at $a$ if
$$
              3^j(z+1)-1\in F_{a,P_a+j}.
$$
Here $F_{u,p}$ is the joint cell and the scalar $F$ in (4) is the series. Always $j=0$ is marked. So is $j=1$ for large $R$. If the first odd run of $z$ ended at a multiple of four, the [first switch identity](phase-packets.md#6-a-compulsory-extra-branch-beyond-the-all-odd-limit) would place $(z-1)/2$ at phase $a+1$ with odd count $P_a$, whereas $P_{a+1}=P_a+1$. Hence the other identity places $3z+2$ in the required cell. Write $J_a$ for the set of marks.

For each **fixed** $k\ge0$ and all sufficiently large dates along (1) there are exact identities
$$
 \begin{split}
 n_k^+&=\#F_{a,P_a+k}=\sum_{j\in J_a} c_{k-j},\\
 n_k^-&=\#F_{t,P_a+k}=\sum_{j\in J_a} c_{k+1-j},
 \end{split}                                                     \tag{6}
$$
using $c_i=0$ for $i<0$. We do not assert uniformity in $k$.

For the first row, any site $y$ belongs to the interval from (5) of the phase estimate. Thus $y=3^k(z+1)-v$ with $v$ a bounded integer depending on $k$ and the bound in (1). The first $R$ parities of $y$ are those of $-v$, by the parity bijection modulo $2^R$ extended to all integers. There are at most $k$ evens among them. Otherwise the odd count would fall below the bottom during the run. Each possible $-v$ must therefore have at most $k$ evens on its whole infinite path once $R$ exceeds a fixed cutoff, since there are only finitely many candidate integers. The only integer with an infinite all-odd trajectory is $-1$ by divisibility of its translate by 1 by every power of two. Thus $v\in\mathcal V$ and $e(v)\le k$.

Let $\ell$ be the time for $-v$ to reach $-1$. Take $R>\ell$. By the affine difference formula for two integers sharing the same parities,
$$
          T^\ell y=3^{k-e(v)}(T^\ell z+1)-1 .
$$
The right side is also the $\ell$-step image of $3^{k-e(v)}(z+1)-1$ under an all-odd word. Equality of the terminal clocks says exactly that $j=k-e(v)$ is marked. Conversely for each such $v$ and mark the formula gives a positive start for large $z$ and proves that it lies in the asserted cell. This is the first identity.

At $t$ the center is $2\cdot3^k b$ and $S_t\le2 S_a$ by the exact branch weights. Write $y=2\cdot3^k(z+1)-v$ with bounded $v$. Now at most $k+1$ even departures are possible through the initial zero and the subsequent $R$ ones of the boundary. The same argument gives $e(v)\le k+1$. Take $\ell\ge1$ large enough for the negative path to reach $-1$. At time $\ell$ the result is $3^{k+1-e(v)}(T^{\ell-1}z+1)-1$. Comparison with the marked start advanced by $\ell-1$ gives the second identity, again in both directions.

## 3. Summing only the signed change

Set $G(a)=\sum_{j\in J_a}3^{-j}\in[4/3,3/2]$. The asymptotic formula is
$$
 \boxed{\quad b(S_a-S_t)
               =\frac32-\frac12 F G(a)+o(1).\quad}              \tag{7}
$$
In particular the lower bound (2) holds with $\delta=1/5$ by (5).

The issue is that the two positive sums defining the left side might have substantial mass arbitrarily far above the bottom. To justify (7), let $d_k$ count members of $F_{a,P_a+k}$ in residue $2\bmod3$. By the zero step, $d_0=0$, and the predecessor identity gives $n_k^-=n_k^++d_{k+1}$. The actual signed change is
$$
 b(S_a-S_t)=\tfrac12\sum_{k\ge0}3^{-k}(n_k^+-3d_k).
$$
The tail at $k>K$ is $O_A((1+K)^{-A})$ by [the signed bound (7)](phase-packets.md#4-an-integer-heat-equation-and-its-actual-error) applied at $a$ with $Z=3^{K+1} b S_a$. Here $b S_a\ge1$ from the occupied bottom and it is bounded by (1). That uniform tail is the place where the clock-preserving comparison matters.

The truncation through $K$ equals
$$
  \sum_{k=0}^{K}3^{-k}(n_k^+-\tfrac12 n_k^-)
                           +\tfrac12 3^{-K} d_{K+1}.
$$
For fixed $K$, take the dates large enough to apply (6) through $K+1$. The last term is $O((2/3)^K)$ by (4). Substituting the two convolutions in (6), their infinite extensions cost only $O((2/3)^K)$ in the same way. They sum to $F G(a)$ and $3(F G(a)-1)$ respectively, with coefficient 1 at level zero removed in the second expression. Take the limsup of the error at fixed $K$, then send $K$ to infinity. This proves (7) without assuming tightness of the individual positive sums.

## 4. A coherent switch and the sparse case

If $\epsilon_{t-1}=1$ as well as (1), then, for all sufficiently large such dates, the bottom at $t-1$ maps to the **even** member of the bottom at $t$, which maps to $z$. Indeed by (6) the bottom at $t$ is exactly $\{2z,2z+1\}$, since the only possible $v$ are 2 and 1 and both marks occur. The image of a bottom member from $t-1$ must be $2\bmod3$. If $2z+1\equiv2\bmod3$ then $z\equiv2\bmod3$, impossible by the zero at $t$. Hence the image is $2z$ and $z\equiv1\bmod3$. Injectivity makes the bottom at $t-1$ a singleton. All the preceding layers linked to it by ones are also singletons and follow one genuine integer path.

If the run beginning at $a$ ends with a single zero followed by another run of ones whose length also tends to infinity, and the analogue of (1) holds at the new switch, (7) sharpens to
$$
              b(S_a-S_t)=\frac32-\frac23 F+o(1).                 \tag{8}
$$
In fact after the long initial $R$ odd steps the actual site goes to the next singleton $z'$ by the preceding coherence statement. For each fixed marked $j$ the start $3^j(z+1)-1$ follows $R$ odds, then one even step, reaching
$$
                         3^j(z'+1)-(3^j+1)/2 .
$$
It is at offset $j$ in odd count. By §2 applied at the new singleton this would require $(3^j+1)/2\le2^j$. That is false for $j\ge2$. Thus $G(a)=4/3+o(1)$ by the geometric tail. This excludes extra fixed copies in the scaling limit, even if the neighboring runs have very different lengths.

Here is a rate version of (3). Write $\gamma=\log_2 3$, $\lambda=\gamma-1$. Suppose $D_t$ is bounded and $\limsup(D_{t+1}-D_t)<1/5$. Then
$$
                 \limsup_{h\to\infty}\frac{\log_2\mu_h}{h}
                        <\lambda .                               \tag{9}
$$
Call a date strict if $b_t=\mu_t$. All such dates have $\epsilon_t=1$, since a zero would lower $b$ immediately. In a run of ones containing a strict date, the first date of the run is itself strict, because $b$ increases throughout the run. No run continues forever. Otherwise every bottom member at its first date would be a positive integer with all odd departures.

If there are arbitrarily long runs containing a strict date, apply (1) to the zero preceding each such run. We have $\mu_t=\mu_{t+1}=b_{t+1}$, hence $b_{t+1}S_{t+1}=O(1)$ and $D_{t+1}-D_t=b_{t+1}(S_{t+1}-S_t)+o(1)$. This contradicts (2). Thus all runs containing a strict date have bounded length, say at most $H$, after any fixed initial exceptions.

Let $z_h$ count zeroes from date 0 up to $h-1$. The envelope can increase only at a strict date and its log increases by at most $\lambda$ there. Consequently
$$
 \log_2\mu_h\le O(1)+
         \min\{\lambda h-\gamma z_h,\ \lambda H(z_h+1)\}.
$$
The first bound uses $\mu_h\le b_h$. Optimizing over the real variable $z_h$ bounds the limsup in (9) by $\lambda^2H/(\gamma+\lambda H)<\lambda$.

If $P_t/t\to1$, then $\log_2 b_t/t\to\lambda$ and the same limit holds for $\mu_t$, since $b_u\ge 2^{(\lambda-\eta)u}$ for every sufficiently large $u$ at each $0<\eta<\lambda$. The contrapositive of (9) gives (3). More generally (9) applies directly to any reference ray on those dates where its height is at most a subexponential factor times $\mu_h$. A much higher ray need not attain its component's minimum.

## 5. Status

This analysis uses the [historical all-clock winner comparison](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b11471413a) and [its first-switch exclusion](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-43028b250a) at a moving bottom. The change of phase mass is an application of [harmonic arrivals on an escape](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1ec045a3e0), with two clocks and the weighted width estimate. This is a paper argument. It does not prove that $D_t$ is bounded or rule out the recurrent jumps in (2). Any use to settle boundedness has to eliminate these cases and the slower minimum rates. No claim about cycles is needed.

## 6. Obtaining bounded width and tightness from a lower rate

We can **remove** the bounded-$D$ assumption from (3). The useful one-sided hypothesis at one date $a$ is
$$
           b_{a+j}\ge B\,2^{\eta j}\quad(j\ge0)
                   \qquad(B>0,\ \eta>0).                        \tag{10}
$$
The base $B$ can be smaller than $b_a$. There are two conclusions:
$$
 \begin{split}
 S_{a+j}&\ll_\eta B^{-1}2^{-\eta j}\quad(j\ge0),\\
 \sum_{k\ge K} r_{a,P_a+k}
        &\ll_{\eta,A} S_a(1+K)^{-A}
                   \quad\text{if } B=b_a,\quad A>0 .
 \end{split}                                                      \tag{11}
$$
Here $r_{i,p}$ is the mass of the exact joint cell.

For the first bound it suffices to bound $B S_a$, then restart at $a+j$ with base $B2^{\eta j}$. Take the first $d\ge1$ with $S_{a+d}\le S_a/2$. It exists by (2) of the phase estimate. Since $S_{u-1}\le 2 S_u$, we have $S_{a+j}\ge S_a/4$ through $d$. Also $S_{a+j}\ll S_a$ and $m_{a+j}\ge c_0\mu_{a+j}\ge c_0 B 2^{\eta j}$. Apply the signed estimate (7) there with power two:
$$
 \frac{S_a}2
 \le \sum_{j=1}^d |S_{a+j-1}-S_{a+j}|
 \ll S_a\sum_{j\ge1}\frac1{(\log(2+c_0 B S_a 2^{\eta j}/4))^2}.
$$
The last sum tends to zero as $B S_a\to\infty$ at fixed $\eta$, by dominated convergence. This proves the first bound.

For the second, let $L=\lfloor K/2\rfloor$. Iterate the [integer heat equation (6)](phase-packets.md#4-an-integer-heat-equation-and-its-actual-error) from $a$ through $a+L$. Its averaging step is an average of two translations; in the forward time of this iteration the $p$ indices never decrease. Starting at offset at least $K$, at every step the indices are therefore at least $K-L$ above the current bottom, because $P$ increases by at most one per step. Summing over the initial tail, the total final mass is at most $S_{a+L}$. At any intermediate date $u$ the absolute error summed over that tail is $O_A(S_u(1+K)^{-A-2})$ by (7) there with $Z=3^{K-L}$, using $b_u S_u\ge1$. By the first bound, $S_{a+L}\ll_\eta 2^{-\eta L}/b_a\le O_\eta(2^{-\eta L} S_a)$ and $\sum_{j\ge0}S_{a+j}\ll_\eta S_a$. This proves the second bound. No summation of the positive profiles over an uncontrolled range of clocks was used.

### 6.1. An unconditional consequence at maximal bottom rate

Suppose $P_t/t\to1$, equivalently $\log_2 b_t/t\to\lambda$. Fix $0<\eta<\lambda$. Apply the run argument of §4 to the sequence $\widetilde b_i=b_i2^{-\eta i}$. It tends to infinity with log rate $\lambda-\eta$. Its zero steps still decrease and its one steps increase at rate $\lambda-\eta$. There are $o(h)$ zeroes through $h$. If the runs containing a strict date for this new sequence had bounded length, its lower envelope would have log growth $o(h)$, contradicting its rate $\lambda-\eta$. Use strict comparisons in this argument, choosing the last occurrence in a tie. The envelope increases only where the current value is its last minimum.

There are consequently arbitrarily long runs whose **first** date $a$ satisfies (10) with $B=b_a$. By (11), hypothesis (1) holds at their preceding zeroes $t=a-1$, without any a priori width bound. As before $\mu_t=\mu_a=b_a$. By the tightness in (11) and (6) we have, on these runs,
$$
 \begin{split}
       D_a&=F G(a)+o(1),\\
       D_t&=\tfrac32(F G(a)-1)+o(1).                              \tag{12}
 \end{split}
$$
Indeed $b_a S_a$ is bounded, so the relative tail in (11) gives an absolute tail after multiplication by $b_a$. The second equality follows from (7) and the first. Passing from $b_a$ to $m_t$ and $m_a$ costs $o(1)$ by (5) of the phase estimate.

In particular **every maximal bottom rate forces (3)**. Even if $D_u$ is unbounded elsewhere, it must return infinitely often to a bounded region and jump up there by at least $1/5-o(1)$. If the gaps between the zeroes tend to infinity, the assumption (10) holds at *every* sufficiently late start of a run with some fixed $\eta>0$: for example spacing at least four gives at most $j/4$ zeroes among the first $j$ steps from such a start, so use $\eta=\lambda-\gamma/4$. By (8), $G(a)\to4/3$ at those dates. Thus
$$
                D_a\to4F/3,\qquad D_{a-1}\to 2F-3/2.             \tag{13}
$$
The coherence proved in §4 now means a single positive integer trajectory follows every bottom from some date on, including the even choice at each zero.

## 7. Finite replay and provenance

Run `python -B atg/phase_packets.py --check` from the repository root. The [verifier](phase_packets.py) checks [the recorded integer and rational values](phase-packets.json), including (5) and the lower bound $7877/39366>1/5$ in (7).

As finite controls take $R=8,16,32,64$ and construct a positive $z=2^R u-1\equiv1\bmod3$ with $3^R u\equiv-1\bmod2^{R+1}$. Thus the observed word from $z$ is $1^R01^R$ through $2R+1$ departures. Enumerate actual positive ancestors of its endpoint, grouping by the number of even steps. Through offsets $0,\ldots,5$ the sets are exactly the predicted negative-basin lists in (6) with the two core indices 0 and 1, giving counts $(1,2,3,4,5,7)$ just after the zero and $(2,3,4,5,7,10)$ just before it. These are finite preimage sets for a fixed endpoint, with no assumption on its future. The verifier also checks the first-switch paths at 2,048 inputs.

The sign matters. For $3x-1$ the positive 1 itself has an infinite all-odd trajectory. For $3x+5$ the trit-integer predecessor formula at 1 includes $-1$, outside the positive forest. A planted change at $26$ replacing its half by $14$ changes its two-step endpoint from 20 to 7 and breaks the first-switch meeting. The estimates here are deductions for the original positive law.

Mali's local searches included “Collatz component clock minimum parity phase escaping invariant”, “inverse Collatz greedy minimal 3-adic predecessor clock”, “Collatz first halving 3x+2 predecessor (x−1)/2”, and “Collatz exponential growth parity lower density”. Compare also [the all-clock transfer at proportional time](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9e5f88eb87). The claimed formulas concern the moving minimum and exact clock mass. They do not replace the earlier enumeration or the all-clock density estimates. See the [phase handoff](handoffs/phase-packets.json) and the [sparse handoff](handoffs/sparse-boundary.json).
