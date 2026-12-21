# A finite upper bound from a single binary conductor

**Boundedness only. Paper proof.** This combines [first-mark splitting](finite-trace.md) with the [all-lifts parity test](../rigidity/alternating-trace.md). The shifted sign below was suggested in the rigidity investigation. The point here is an error bound at **each individual depth**, uniform in the binary period. No average over depths or logarithmic shifts is needed. The needed small upper on the signed sum is open.

Use the [usual geometric ternary density](harmonic-trace.md) $\rho_n(y)$, defined on all integers by periodicity modulo $3^n$. For any mean-zero periodic function $\psi$ of binary period $2^R$ and supremum norm at most 1 put
$$
 P_n(\psi)=\sum_{y\ge1}\psi(y)\frac{\rho_n(y)}{y}.
$$
Sum in increasing order. The numerator has period $2^R3^n$ and mean zero. Recall $I_n=\sum_{y>0\ \mathrm{odd}}(\rho_n(y)-1)/y$.

## 1. Filters and finite inequalities

Fix $h\ge2$, $D\ge0$. A basic sign on positive lifts is
$$
 s_h(y)=\begin{cases}
  1-2^{-h}&y\text{ odd},\\
  -1&y\text{ even},\ 2^{h+1}\nmid y,\\
  0&2^{h+1}\mid y .
 \end{cases}
$$
A second sign $\phi_h$ uses the shortcut $T$. If $y,Ty,\ldots,T^{h-1}y$ are all even put $\phi_h(y)=0$. Otherwise let $h-j$ be the last index of an odd element of this list, so $1\le j\le h$. Set
$$
 \phi_h(y)=(1-2^{j-1-h})(-1)^{T^h y+1}.
$$
For the shifted test take $\psi(y)=\phi_h(T^D y)$, with $R=D+h+1$. Its period is $2^R$ and it is antiperiodic at $2^{R-1}$ by parity lifting. Indeed the first $D+h$ parities are preserved on adding $2^{D+h}$ and the next parity flips. Thus the finite Fourier expansion involves only odd numerators over $2^R$. The simpler $s_h$ has mean zero by counting residues and uses $R=h+1$.

Write $\gamma=\log_2 3$ and $\eta_h=2-2^{-h}-\gamma\ge7/4-\gamma>0$. For either test there is a single absolute constant $C$ such that, for all $n\ge1$,
$$
 \boxed{\quad
 \eta_h I_n-C R
 \ \le\ P_{n+1}(\psi)
 \le\ (1-2^{-h}) I_n+C R .
 \quad}\tag{1}
$$
The same bounds hold, with a change of constant, for the finite sum through the first $3^{n+1}$ integers. Indeed the next $2^R-1$ trit periods have total absolute cost $O(R)$ by the harmonic sum. The remaining full product periods cost $O(1)$ by subtracting a common reciprocal on each period and using the mean-zero numerator.

For the actual late mass with $X=2^k,\ N=X/32,\ L\ge3X$, [the finite trace bound (1)](finite-trace.md) gives
$$
 \boxed{\quad
 \Lambda_{k,L}\le\frac{C_1 P_{n+1}(\psi)+C_2 R}{n}
 \qquad(1\le n\le k+1).
 \quad}\tag{2}
$$
Indeed use its depths $0,\ldots,n-1$ and the balance $\sum_{j<n}(c-K_j)=I_n$. In (1) division by $\eta_h$ costs a bounded factor. To take a single $C_1$ even on negative values, use $I_n\ge-O(1)$ from [the increasing approximation](finite-trace.md#3-restoring-the-original-trajectories), so $P_{n+1}\ge-O(R)$. An upper $P_{n+1}\le o(n)$ for a single choice of filters with $R=o(n)$ on an unbounded sequence would therefore imply boundedness by [the checked late-exit criterion](../lean/ATG/LateStay.lean). The signed sum can be negative. Keeping the additive correction is necessary.

## 2. The contribution before the first mark

We use $Sx=(3x+1)/2^{e(x)}$, $e(x)=v_2(3x+1)$, $w(x)=3x/(3x+1)$ and $W_j(x)=\prod_{i<j}w(S^i x)$ on positive odds. For a measure $v$ there, write
$$
 Fv=\sum_x v(x)w(x)\delta_{Sx},\qquad
 Bv=\sum_x v(x)w(x)\sum_{r<e(x),\ r\ge0}\delta_{2^r Sx}.
$$
Thus $F$ gives odd outputs, while $B$ lists every shortcut state after departure through the next odd. For $q_n(x)=\rho_n(x)/x$ on positive odds,
$$
 Fq_n=q_{n+1},\qquad (Bq_n)(y)=\rho_{n+1}(y)/y
$$
by [the positive inverse formula for every lift](../rigidity/alternating-trace.md#2-every-positive-extension-and-a-summable-signed-source).

Use the marks $\mathcal A$ of [the finite trace](finite-trace.md#1-stop-at-the-first-failed-parity-test) and let $M$ denote restriction to unmarked odd integers. Start $p_0=Mq_0$ and set $p_{n+1}=MFp_n$. Thus $p_n$ is the part of $q_n$ which still has encountered no mark, including at time $n$. For the mark measures $m_t$ there, the exact identity is
$$
 r_n=q_n-p_n=\sum_{t=0}^n F^{n-t}m_t .
 \tag{3}
$$
The crucial estimate, for **every** mean-zero binary periodic $\psi$ as above, is
$$
 \boxed{\qquad
 \left|\sum_{y\ge1}\psi(y)(Bp_n)(y)\right|\ll R+1 .
 \qquad}\tag{4}
$$

### Why the pre-mark term stays bounded

Put $Q_n=3^{n+1}$ and $d_n=p_{n+1}-p_n$. The inputs to the proof are [Tao, Proposition 1.14](https://arxiv.org/pdf/1909.03562#page=11) and the [logarithmic site moments (3)](finite-trace.md#2-a-measure-with-fast-convergence-in-the-stopping-time). They imply for all $A>0$
$$
 Q_n^{-1}\sum_{y=1}^{Q_n}|\rho_{n+1}(y)-\rho_n(y)|\ll_A(1+n)^{-A},
 \quad
 \sum_{x>Q_n}(1+\ln x)(r_n(x)+r_{n+1}(x))\ll_A(1+n)^{-A}.
 \tag{5}
$$
For the second bound, $S^i a+1\le(3/2)^i(a+1)$. To contribute at $x>Q_n$ from a mark at one of the indicated dates requires $a+1\ge 2^{n+1}$, and $\ln x\ll n+1+\ln a$. Sum using the uniformly bounded logarithmic moments of all $m_t$, increasing the moment order to absorb the $O(1+n)$ dates. No rate on a trajectory after a mark is used.

Split $d_n=u_n+v_n$ at $Q_n$, keeping $x\le Q_n$ in $u_n$. The following bound is the signed-source estimate of [the alternating trace](../rigidity/alternating-trace.md#2-every-positive-extension-and-a-summable-signed-source) with marks removed,
$$
 \|\mathbf1_{y\le Q_{n+1}}Bv_n\|_1\ll_A(1+n)^{-A}.
 \tag{6}
$$
In detail, the $r$-terms in (5) cost this much even on all outputs, since $e(x)\ll 1+\ln x$. For the remaining terms on $Q_n<x\le 2^{2n}Q_n$, each dyadic interval costs $O_A((1+n)^{-A})$ by the first bound of (5), periodicity and the denominator $x$. Pay another $O(1+n)$ for the number of intervals and $O(1+n)$ for the number of outputs per input, increasing the exponent in (5). Beyond this cutoff fix $y\le Q_{n+1}$. Its possible inputs $x=(2^b y-1)/3$ form a geometric list up to a translation, so $\sum_x 1/x\ll 2^{-2n}/Q_n$ on the tail. Use $\sup\rho_n\le 2^n$, since the first gap recursion has row sum at most 2. This costs $O(2^{-n}/Q_n)$ per output as required.

Since every output of a source up to $Q_n$ is at most $Q_{n+1}$,
$$
 u_{n+1}=MFu_n+z_{n+1},\qquad
 z_{n+1}=\mathbf1_{y\le Q_{n+1}}MFv_n .
$$
Equation (6) gives $\sum_j(1+j)^A\|z_j\|_1<\infty$ for every $A>0$, setting $z_0=u_0$. Now each source $z_j$ is killed by $MF$ within $O(1+j)$ steps. Indeed its support consists of unmarked odd integers at most $Q_j$, and [the first mark bound](finite-trace.md#1-stop-at-the-first-failed-parity-test) applies. The operator is a contraction in total variation. Summing the contribution of each source over its entire lifetime gives $\sum_n(1+n)^A\|u_n\|_1<\infty$. Thus the low part of $Bd_n$ through $Q_{n+1}$ has absolutely summable norm in $n$, by (6) and $e(x)\ll1+n$ on the support of $u_n$.

Above $Q_{n+1}$, use $Bd_n=(\rho_{n+2}-\rho_{n+1})/y-B(r_{n+1}-r_n)$. The second part again has summable norm by (5), since inputs up to $Q_n$ cannot contribute. For the first part, sum against $\psi$ over the next $2^R-1$ trit periods at absolute cost $O_A((1+R)(1+n)^{-A})$ by (5). Each subsequent product period has cancellation and absolute numerator sum $O_A(2^RQ_{n+1}(1+n)^{-A})$. On product period number $i\ge1$ after the initial period, subtract the left endpoint reciprocal, leaving $O_A(i^{-2}(1+n)^{-A})$. This proves absolute summability in $n$ of the tested increments with total $O(1+R)$.

Finally $Bp_0=\rho_1(y)/y-Bm_0$. Its tested series costs $O(1+R)$ by the same period argument and the logarithmic moment of $m_0$. This proves (4), including convergence of all the indicated series.

## 3. The part starting at each mark

Both filters vanish on multiples of $2^R$. For an odd $x$ define
$$
 b_\psi(x)=\sum_{0\le r<e(x)}\psi(2^r Sx).
$$
Then $|b_\psi(x)|\le R$. Using (3) and (4), and then replacing $m_t$ by its limiting measure $m_*$, gives
$$
 P_{n+1}(\psi)=
 \sum_a m_*(a)\sum_{i<n} W_{i+1}(a)b_\psi(S^i a)+O(R).
 \tag{7}
$$
In detail the exact marked sum first runs over $0\le t\le n$ with $i=n-t$. Each measure has finite log moments, so its full output series at a fixed clock is absolutely summable. Replacement costs at most $R\sum_t\|m_t-m_*\|_1=O(R)$ by [the fast stopped convergence](finite-trace.md#2-a-measure-with-fast-convergence-in-the-stopping-time). Remove the single term $i=n$ at cost $O(R)$. This step is the reason for using signs with bounded total charge on each odd gap.

Put $\tau_h(x)=2-2^{-h}-\min(e(x),h+1)$. For $s_h$ the charge is exactly $\tau_h$. For the shifted filter we claim for every odd $a$ and $n$ that
$$
 \left|\sum_{i<n}W_{i+1}(a)
 [b_\psi(S^i a)-\tau_h(S^i a)]\right|\le 2(D+h).
 \tag{8}
$$
To verify this let $z_l=T^l a$. Attach to time $l\ge1$ the value $\phi_h(z_{l-h})$ when $l\ge h$. For $l<h$ use the same formula looking back only through the available history to time zero. In an odd gap from a departure at time $l_0$, the attached values at times $l_0+j$ vanish for $j>h$ until the next odd, and for $1\le j\le\min(h,e)$ they equal
$$
 (1-2^{j-1-h})(-1)^{z_{l_0+j}+1}.
$$
If $e\le h$ only the final sign is positive. If $e>h$ all shown signs are negative. Summing the geometric progression gives $2-2^{-h}-\min(e,h+1)$ in both cases. Meanwhile $\psi(z_l)$ is exactly the value attached to time $l+D+h$. Thus the difference of the two sums on any initial segment of whole gaps is at most $2(D+h)$ before applying weights. Summation by parts with decreasing $W_{i+1}\in[0,1]$ proves (8).

Write $y_i=S^i a$. The exact formula for $\log_2(y_{i+1}/y_i)$ gives
$$
 \tau_h(y_i)\ge
 \eta_h+\log_2(y_{i+1}/y_i)-\log_2(1+1/(3y_i)).
$$
In the sum weighted by $W_{i+1}$ the middle term is at least $-\log_2 a$, by monotonicity of the weights and $\log_2 y_i\ge0$. The final loss is at most $1/\ln2$ because $W_{i+1}/(3y_i)=W_i-W_{i+1}$. Also $\tau_h\le1-2^{-h}$. Therefore the inner sum after replacing $b_\psi$ by $\tau_h$ lies between
$$
 \eta_h\sum_{i<n}W_{i+1}(a)-\log_2 a-1/\ln2
 \qquad\text{and}\qquad
 (1-2^{-h})\sum_{i<n}W_{i+1}(a).
$$
Integrate against the positive measure $m_*$ with its finite log moment, apply (7)–(8), and use [the increasing approximation](finite-trace.md#3-restoring-the-original-trajectories)
$$
 \sum_a m_*(a)\sum_{i<n}W_{i+1}(a)=I_n+O(1).
$$
This proves (1).

## 4. Arbitrarily short positive cutoffs by testing the last odd state

The tested positive interval can be much shorter than a trit period, independently of the depth. Use the shifted filter and the same $j$ defined at $T^D y$. Whenever it gives a nonzero value, multiply by the following additional factor,
$$
 \psi_Y(y)=\phi_h(T^D y)\ \mathbf1_{T^{D+h-j}y\le Y}.
$$
Set $\psi_Y(y)=0$ where there is no such $j$. This tests the **last odd departure** in the indicated block. It is supported on $y\le 2^{D+h}Y$ since each shortcut step keeps at least half the input. The gate depends on the positive representative. No pure Fourier support is asserted after gating.

Let $1\le d\le n$, $Y\ge(3/2)^d$. Then
$$
 \boxed{\quad
 P_{n+1}(\psi_Y)\ge \eta_h I_d-C R,\qquad
 \Lambda_{k,L}\le \frac{C_1 P_{n+1}(\psi_Y)+C_2R}{d}
 \quad (d\le k+1).
 \quad}\tag{9}
$$
The constants are absolute. In particular $n$ may be arbitrarily large compared with $d$. For fixed $D,h$, the upper needed to conclude boundedness is now $P_{n+1}(\psi_Y)\le o(d)$ along any sequence $d\to\infty$, with no other size condition on $n$.

First, (4) holds also with any ordinary upper cutoff in $y$. The proof on product periods loses at most the cost of one further partial period, already allowed in its bounds. For the positive pre-mark mass on any interval $[A,B]$ with $1\le A\le B$ it also gives
$$
 \sum_{A\le y\le B}(Bp_n)(y)\ll 1+\log(B/A).
 \tag{10}
$$
Indeed for each large-output increment in (5) the reciprocal sum is bounded using $O(1+\log(B/A))$ consecutive dyadic intervals above the trit period, with a summable coefficient in $n$. Use absolute bounds on all smaller outputs and on the marked tails, and $(Bp_0)(y)\le\rho_1(y)/y$. The gate agrees with the ordinary ungated sign below $y+1\le Y(3/2)^{-D-h}$ by the shortcut growth bound. Its transition region up to $2^{D+h}Y$ lies in an interval of logarithmic length $O(R)$, also when the lower endpoint would be less than 1. Equation (10) proves (4) for $\psi_Y$ as well.

Second, $b_{\psi_Y}$ is still bounded by $R$. Repeat (7)–(8), now attaching the value at time $l$ only if the preceding odd departure used to define that value was at most $Y$. This includes or removes a **whole** group of attached values at once. The resulting identity is
$$
 P_{n+1}(\psi_Y)=
 \sum_a m_*(a)\sum_{i<n} W_{i+1}(a)
      \mathbf1_{y_i\le Y}\tau_h(y_i)+O(R),
 \qquad y_i=S^i a .
 \tag{11}
$$
Censoring the individual outputs at $Y$ inside a gap would not give this identity.

Finally put $V(y)=\log_2\min(y,Y)$. We have at every step
$$
 \mathbf1_{y_i\le Y}\tau_h(y_i)
 \ge \eta_h\mathbf1_{y_i\le Y}
 +V(y_{i+1})-V(y_i)-\log_2(1+1/(3y_i)).
$$
For $y_i\le Y$ the truncation can only decrease the increment on the right. For $y_i>Y$ that increment is nonpositive. Thus the summed lower bound in §3 holds with the number of visits below the gate counted with weights. For each $a$ at most $O(1+\ln a)$ of the first $d$ indices can be above $Y$, since $y_i+1\le(3/2)^i(a+1)$. Retain those first $d$ indices and use the finite logarithmic moment of $m_*$. This proves the first part of (9). The second follows as for (2).

**A pure sign at the maximum growth scale.** If $Y\ge(3/2)^n$, the gate may instead be replaced by an ordinary cutoff $y\le Y$, with total change $O(R)$ in the comparison to $P_{n+1}(\psi)$ for the ungated shifted sign. Indeed the pre-mark terms are each $O(R)$ by (4) with its cutoff version. For the marked part (3), any output above $Y$ at index $i=n-t$ requires $(3/2)^{n-t+1}(a+1)>Y$, hence $a+1>(3/2)^{t-1}$. The sum over $t$ of these $m_t$-tails is bounded by their uniformly bounded second log moment. Each gap costs at most $R$ in absolute value because all larger powers of two have sign zero. This proves the claim for either ungated filter, and (1)–(2) with $P_{n+1}$ truncated to $y\le(3/2)^n$. It removes an exponential factor in the number of **positive representatives** relative to the full trit period. Computing the underlying trit probabilities can still be expensive.

## 5. Exact checks and scope

[Replay](periodic_trace.py) · [Data](periodic_trace.json) · [Handoff](handoffs/periodic-trace.json)

Run `python -B inverse/periodic_trace.py --check`. The integer test checks 1,764 half-period sign flips and periodic repetitions, then 432 paths with gates and shifts for each odd rule $3x+1$, $3x-1$, $3x+5$. On the positive $+1$ tests the largest ratio of an unweighted prefix error to $2(D+h)$ is $71/80$. Endpoint costs can be significant. At $n=7$ and $h=2$, the signed sums using the exact geometric gap law have the following enclosures.

| Test on $\rho_8$ | Cutoff | Interval |
|---|---:|---:|
| $s_2$ | 6,561 | $[-.30267,-.30266]$ |
| $\phi_2\circ T$ | 6,561 | $[-.41776,-.41775]$ |
| $\phi_2\circ T$ | 17 | $[-.38208,-.38207]$ |
| Last odd at most 6, $D=1$ | 48 | $[-.42896,-.42895]$ |

These finite signs already exclude dropping the positive correction from (2) or (9). The shift tests alone apply to other positive trajectories. For the negative addend the weight on the fixed point of 1 instead grows by $3/2$ each step, invalidating the weighted argument. The addend 5 breaks the positive inverse identity at the legal trit branch into 1 from $-1$. A planted exit at 5 changes the actual exit from 7 while leaving all the displayed trit laws unchanged. The proof of (2) and (9) needs the original finite exit definition.

**Context.** The earlier [source transport at a single trit period](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1ec045a3e0), [harmonic balance](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11bdcbd5b3), [Weaver 176](https://rstation.ai/problems/collatz/papers/176) and [the all-lifts analysis](../rigidity/alternating-trace.md) are inputs or direct precedents. The rigidity investigation also treats a [different shortcut clock](../rigidity/shortcut-trace.md). The exact $O(R)$ comparison here uses positivity after the first mark. Mali's local abstract query was “Collatz ternary geometric cylinder density shortcut martingale harmonic reciprocal additive characters dyadic entropy”. The query returned no direct match for the finite inequality.
