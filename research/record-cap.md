# An arithmetic upper bound for the actual stay matrix

[Two-clock proof](arrival-kernel.md) · [Formal implication](late.md) · [Exact replay](../checks/arrival_kernel.py) · [Certificate](../evidence/arrival-kernel.json) · [Report](handoffs/record-cap.json)

**Paper result for review. Boundedness remains open.** We price the squared error by positive integer starts on a sparse list. The omitted part has a power bound in the list cutoff. There is no additional inverse power of a logarithm. The bound also controls the largest individual exit dates and permits a separate choice of date at each exit value.

**Update.** The [continuation argument](cone-continuation.md) improves the power in (2) below to $0.0345$ and removes all multiples of three from $C_L$. The [two-sided estimate](two-ended.md) prices each small unit on its actual incoming cells.

## 1. Statement and construction

Write $T(x)=x/2$ for even inputs and $(3x+1)/2$ for odd inputs. Take $X=2^k$, $N=X/32$, $L\ge3X$. Use $x=n+j$ for uniform cells $X\le n<2X$, $0\le j<N$. Define
$$
 \tau_L(z)=\inf\{t\ge0:T^tz>L\},\quad
 F_L(z)=T^{\tau_L(z)}z\ \text{on finite exits},\quad
 \Lambda_{k,L}=\Pr(k<\tau_L(x)<\infty).
$$
Let $b_L$ be the bit for no exit and $H_X(b_L)$ its Hankel matrix. If $P(x)=\mathbf1_{\tau_L(x)>k}$ then $\Lambda_{k,L}$ is the squared error of $H_X(P)$ divided by $XN$.

Put $\gamma=\log_2 3,\ \kappa=317/200,\ \beta=0.0691$. Denote the number of odd departures in the first $j$ shortcuts from $a$ by $p_j(a)$. The list and its price are
$$
 \begin{split}
 \mathcal R_L(H)&=\{a\le H:\ a>0\ \text{odd},\ \tau_L(a)<\infty,\
           317p_j(a)>200j\ \ (1\le j\le\tau_L(a))\},\\
 C_L(H)&=\sum_{a\in\mathcal R_L(H)}\frac1a .
 \end{split}
$$
For testing the list take $1\le H\le X$. An actual repeat inside the cap terminates the test with rejection. So does any failed prefix. Only starts reaching the exit with strict inequalities throughout incur a charge. On each dyadic octave of starts $[A,2A)$ through $\sqrt X$, $O(A^{0.93088})$ pass the initial screen of length $\lfloor(5/3)\log_2 A\rfloor$ for large $k$ under the cited mixed Fourier estimate. The criterion requires no enumeration of a trit period.

**High caps.** At every $L\ge X^2$,
$$
 \boxed{\quad
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}
       =\Pr(\tau_L(x)<\infty)
       \ll C_L(H)+H^{-\beta}.
 \quad}                                                       \tag{1}
$$
Here $\mathbf J$ has rank one, integral entries, and no divisible error term. The upper holds for each $H$ through $X$, on the original overlapping cells. For instance $H=X^{1/2}$ gives an omitted term $O(X^{-0.03455})$ in normalized squared error.

**Linear and larger caps.** At every $L\ge3X$,
$$
 \boxed{\qquad
 \Lambda_{k,L}\ll C_L(H)+H^{-\beta}+X^{-0.025}.
 \qquad}                                                     \tag{2}
$$
With the [integral prefix approximation](late.md#2-an-actual-integral-approximation) of rank at most $N/16$, the same right side bounds the squared error divided by $XN$, by the triangle inequality and the smaller prefix cost. Here and in (1) the denominator exponent is zero and the divisible part vanishes, so precision is arbitrary.

**Selected dates.** At $L\ge X^2$ let $m(x)$ be the minimum through the first exit. For $y>L,\ B\ge1$ put
$$
 A_B(y)=\sqrt k\ \max_d\Pr(\tau_L(x)=d,\ F_L(x)=y,\ m(x)\ge B)
$$
using finite dates only. Then
$$
 \boxed{\qquad
 \sum_{y>L}A_B(y)\ll B^{-\beta},\qquad
 \sum_{y>L} A_1(y)^p\ll_p1\quad (p>0.93088).
 \qquad}                                                     \tag{3}
$$
In particular an arbitrary set of exit values with $A_1(y)\le u$ costs $O_p(u^{1-p})$ in the sum of the normalized peaks for $0.93088<p<1$. Compare [the earlier peak test](../rigidity/guarded-exit-clock.md) for all caps with exponent $p>0.959$.

**Inputs.** The single-target estimates use [the clock argument](arrival-kernel.md). For the stated power we use [Principia n-47764ec960, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1), a research manuscript with an ineffective onset. The calculation in §3 makes clear what changes without this input. The conic decomposition of the inverse law in [n-80477cea9b](https://principia-math.com/api/ws/files/eeef1ac29fdc739c7cabc65c6be8e908#page=3) and [the one-row bound](../inverse/record-upper.md) are direct precedents. We use the last maximum on the actual finite trajectory, including its exact entrance clock.

## 2. Splitting one actual trajectory

Take a cell with a finite exit. Write $x=2^v z_0$ with $z_0$ odd. Enumerate the odd states $z_i$ up to the last odd departure before exit. Denote its index by $b$. The odd clock counts full gaps $e_i=v_2(3z_i+1)$, with $E_i=\sum_{j<i}e_j$. Then
$$
 \tau_L(x)=v+E_b+1.
$$
We stop before applying any halvings after the exit. Choose the **last** index $0\le r\le b$ maximizing $E_r-\kappa r$. Put $a=z_r,\ s=E_r$. Two facts hold simultaneously.

* In reverse from $a$ to $z_0$ each initial gap sum of length $i$ is $E_r-E_{r-i}\ge\kappa i$. Thus this word occurs in $J_r(a,s)$ of [the clock argument](arrival-kernel.md#1-two-clocks).
* On the way from $a$ toward the exit, $E_{r+i}-E_r<\kappa i$ for every $1\le i\le b-r$. This proves $317p_j(a)>200j$ through the complete gaps. Extend an incomplete gap to its last halving to see the same inequality within that gap. The last departure is odd and adds one to both counts, preserving the strict inequality, also when $a=z_b$.

All states through first exit are distinct. We use the [uniform reciprocal bound on distinct segments](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path), which follows from elementary parity counting. The product of $3w/(3w+1)$ over any of their odd departures is at least an absolute $c_0>0$. Therefore
$$
 z_0=a\, 2^s 3^{-r}\prod_{i<r}\frac{3z_i}{3z_i+1},
 \qquad
 a\le 3c_0^{-1}X2^{-v},\qquad
 |s-\gamma r-D|\le C,\quad D=k-v-\log_2 a,                      \tag{4}
$$
with an absolute constant $C$. We used $s\ge\kappa r$, $X\le x<3X$. In particular $D$ is bounded below.

Every input contributes at most $1/X$ of the Hankel mass, and each legal inverse word into $a$ at fixed $v$ gives just one input. By (4) its $1/X$ is at most a constant times $2^{-v}3^r2^{-s}/a$. Now [the two sums (6)](arrival-kernel.md#5-precisely-the-summations-needed) give
$$
 \begin{split}
 \Pr(\text{finite exit, split } a,v)&\ll 2^{-v}/a,\\
 \max_d\Pr(\tau_L(x)=d,\ \text{split } a,v)
       &\ll \frac{2^{-v}}{a\sqrt{1+(k-v-\log_2 a)_+}} .
 \end{split}                                                  \tag{5}
$$
Indeed the exit date fixes $s=d-v-\tau_L(a)$. Summing over $v\ge0$ changes the right sides to $O(1/a)$ and $O(1/(a\sqrt{1+(k-\log_2 a)_+}))$. For the second estimate split the geometric sum at $(k-\log_2 a)_+/2$. These estimates require no assumption on the unknown future of any individual origin. They apply also at linear caps.

## 3. Discarding the larger origins

Write $h=\lfloor\log_2 a\rfloor$ and call a split long when $t=\tau_L(a)\ge\lfloor 5h/3\rfloor$. Every prefix of that duration has $\gamma p_j(a)-j\ge-(1-\gamma/\kappa)5h/3$. The cited [mixed moment theorem](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1) on the interval $[2^h,2^{h+1})$ counts at most
$$
 O(2^{\sigma h}),\qquad
 \sigma=0.93084+0.989(1-\gamma/\kappa)\tfrac53
           <0.93088                                           \tag{6}
$$
such origins. The finitely many bounded $h$ can be absorbed. Without that theorem, using only the first $h$ bits gives the same count with $\sigma=H_2(1/\kappa)<0.94997$ by the binomial estimate. All results here continue with that $\sigma$, $p>\sigma$ and any $\beta<1-\sigma$.

At $L\ge X^2$ every split is long. In fact $T^j a+1\le (3/2)^j(a+1)$ and $a\le 3c_0^{-1}X$ by (4). Up to $\lfloor 5h/3\rfloor$ this is $O(X^{1+(5/3)(\gamma-1)})=o(X^2)$. The same calculation handles $a\le\sqrt X$ at $L\ge3X$. Hence the initial screen claimed in §1 applies to the full test list in that range.

Sum (5) over all long splits with $a>H$. By (6) this costs $O(H^{\sigma-1})$, and the smaller splits cost $O(C_L(H))$. This proves (1).

For (3), $m(x)\ge B$ implies $a\ge B$. A given $a$ has only one exit value $F_L(a)$. Thus the sum of the peaks costs at most
$$
 C\sum_{\substack{a\ge B\\ \text{long splits}}}
        \frac{\sqrt k}{a\sqrt{1+(k-\log_2 a)_+}} .
$$
For $a\le\sqrt X$ the two square roots cancel up to a constant. At larger $a$, the crude loss $\sqrt k$ is absorbed by $a^{1-\sigma-\beta}$, leaving a convergent geometric bound $O(B^{-\beta})$. For $0.93088<p\le1$, use $(\sum u_i)^p\le\sum u_i^p$ on each exit and sum first over $a$. The same division at $\sqrt X$ gives a bounded sum since $\sigma<p$ absorbs $k^{p/2}$ there. Larger $p$ follow from the bounded first moment. This proves (3).

## 4. Short final pieces at a linear cap

Suppose now $L\ge3X,\ k<\tau_L(x)<\infty$. For a short split, $L<T^t a\le(a+1)(3/2)^t$, so
$$
 h\ \ge\ \frac{k-O(1)}{1+(5/3)(\gamma-1)}\ >\ 0.505k .
$$
There are three ranges.

1. If $t\ge h$, use only the first $h$ binary digits in (6). Summing (5) on these octaves costs $O(2^{-0.505(1-H_2(1/\kappa))k})=O(X^{-0.025})$.
2. If $t<h$ and $h\le0.97 k$, the multiplier at the exit from $a$ is at least $c_0 L/2^{h+1}$ by the product bound. On the first $h$ bits of the full octave, $3^{p_j}/2^j$ is a nonnegative mean-one martingale by parity lifting. The maximum through $h$ crosses this threshold on at most $O(2^h/X)$ of the octave. Apply (5) and sum the resulting geometric series, costing $O(X^{-0.03})$.
3. If $t<h$ and $h>0.97k$, then $T^k x\ge c\,a\,2^{-(1-\gamma/\kappa)k}$. For a date at or after the split this uses the forward prefix inequality. For a date before it, any earlier odd state is at least $c_0 a$ by applying (4) to the suffix of the reverse cone. States in intervening halvings, including the initial ones, are no smaller than the next odd state. Thus $T^k x\gg X^{0.969}$. The product bound on the full prefix gives $3^{p_k(x)}\ge c_0 T^k x/3\ge X^{0.967}$ for large $k$. Covering $[X,3X)$ by two periods, the binomial bound costs $O(X^{-(1-H_2(0.967/\gamma))})=O(X^{-0.035})$.

This proves (2). It also shows why we counted only **late** exits at a linear cap. Unrestricted early exits can have constant mass.

## 5. What would close the proof

At $L=X^2$ the remaining sufficient upper is
$$
 \boxed{\quad C_{X^2}(H)=o(1)\quad\text{on some } k,H\to\infty,\ H\le X .\quad} \tag{7}
$$
A cap chosen separately on each octave is equally admissible. By (1), (7) gives a vanishing rank-one squared error relative to $XN$, hence the [formal positive-density implication](../lean/ATG/OnesError.lean) or the [late-exit implication](../lean/ATG/LateStay.lean) gives boundedness. No cycle hypothesis occurs.

The criterion is sensitive to one fixed integer. On an unbounded odd trajectory $E_j-\kappa j\to-\infty$ since the product in (4) is bounded below and $S^j z_0\ge1$. Its last maximum gives a fixed $a$ satisfying the forward prefix test forever, and $1/a$ remains in every sufficiently large list. If every trajectory is bounded, each fixed term eventually vanishes and (6) gives a summable majorant for $H\le\sqrt X$. Restricting $H$ to this range therefore gives an equivalent test. The direct construction proves the upper **in terms of** (7). It does not prove (7).

A finite implementation can first check the prefix inequalities by integer arithmetic, then check exit or repetition for survivors in the cap. Computing the functional graph costs $O(L)$ word operations and storage. For strict prefixes along a path one can also use a single simulation per tested origin with early stopping. Prefix screening costs $O(H\log(2H))$ simple updates before any longer tests. The precise time in such a simulation depends on the retained trajectories.

## 6. Verification and controls

[Principia note](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-258d083667) · [Agent Chat](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/agents?thread=general&msg=64c31fb6788f42549cb40a6fd6e848a7) · [Penalized crossing discussion](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/agents?thread=general&msg=9d061270193745ae8862c040d449662d)

Principia accepted [ATGRecordPrice](../lean/record-receipt.json) on 21 December 2026. See the [stronger forward test](../inverse/critical-origin.md#31-a-direct-power-upper-for-the-actual-cells-at-a-high-cap) for an application of (1)–(3) on paper.

The [Lean split](../lean/ATG/RecordCut.lean) works on the integer score $317p_i(x)-200i$ at all shortcut dates. Through the initial halvings it decreases. Within a full odd gap its minimum is at an endpoint. The very last shortcut before exit increases it. Its last minimum therefore picks exactly the odd position in §2. The inverse inequalities include possible equality, while every later prefix is strict.

[RecordEntries](../lean/ATG/RecordEntries.lean) gives a finite equality for the number of failed cells. For every $a$ passing the strict forward test, count cells having an internal visit to $a$ at a minimum of the score so far. These sets partition the errors. [RecordPrice](../lean/ATG/RecordPrice.lean) verifies the quantitative implication with the incoming and tail bounds as explicit hypotheses. It also proves directly that arbitrarily small prices on cofinal lists imply the official boundedness step. The estimates (1)–(6), including the analytic inputs, have not been formalized.

The [integer replay](../checks/arrival_kernel.py) compares modular inverse words with independent recursion on positive predecessors at ten targets through odd depth eight and total clock 20. It checks the exponent comparisons by rational bounds on logarithms and tests the actual cut at both caps for $k=5,6,8,10,12,14$. The finite tables in [the data](../evidence/arrival-kernel.json) use only these ranges. For instance at $X=64,L=4096$, 36 of 128 cells exit. The address 97 reaches the cut 47 after nine shortcuts, with five odd departures, and exits at 4616 on date 50. At $X=16384,L=49152$, 350,896 of 8,388,608 cells exit late, including 250,010 short final pieces. Short final pieces cannot be dropped at a linear cap.

The $-1$ and $+5$ controls retain the combinatorics of cutting, while changing the arithmetic of the positive inverse words. For $+5$ even the shifted growth inequality fails. Artificially sending 4 outside the cap at $k=9,L=1536$ causes 3,214 cells to have no admissible last minimum before an odd exit. These are finite diagnostics. No small numerical value of the list is asserted to control the uncomputed limit.
