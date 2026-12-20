# Compressing the actual overlapping columns

**Paper construction, with a genuine gap.** A balanced merger gives two useful upper estimates on the original consecutive matrix. The first is a rank budget with relative error tending to zero. The second uses a specified rank-one matrix and replaces all the successive starts by a much smaller list of inputs of the form $2^h a-1$. The reference list still has to be controlled.

[Independent Lean rank theorem](../lean/ATG/Octaves.lean) · [Official reductions](../lean/ATG/Targets.lean) · [Replay](../checks/anchors.py) · [Data](../evidence/anchors.json) · [Handoff](handoffs/anchors.json)

## What is known about pairs

Put $X=2^k,N=X/32$ and use $T(2n)=n,T(2n+1)=3n+2$. Let $F_s(c)$ be the fraction of the $2^s$ input residues on which $n$ and $n+c$ have not met by $s$ steps with equal times and equal numbers of odd departures. The event is periodic modulo $2^s$. On a fixed pair of parity words the two outputs are affine with the same slope exactly when the counts agree. For $c\ne0$ the input used here is

$$
 F_s(c)\ \le\ C\sqrt{\frac{1+\log(2+|c|)}{s+1}},\qquad F_s(0)=0. \tag{1}
$$

See [Leen, *Exact rates in Collatz synchronization*, Theorem 2.11](https://doi.org/10.5281/zenodo.23268751), also [Petojević and Tamura, pp. 4–5, Theorems 13.19 and 13.49](https://arxiv.org/pdf/2611.39424#page=4) for the specialization to bases 2 and 3. Both are manuscript inputs. The finite bounds below work with the exact $F_s$ in place of (1). No independence of orbit labels is assumed.

Write $f$ for the true reaches-one bit or either of the [finite bits](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps) with a common cap $L$. Only the uncapped bit and sufficiently high caps can automatically identify labels after a merger. Early exits matter.

## 1. A rank budget on all phases at once

Partition the consecutive offsets into blocks of width at most $w$. For each block choose its first column as its representative and copy that whole column to each position in the block. Call the resulting matrix $Z$. With $E=H_X(f)-Z$,

$$
 \operatorname{rank} Z\le \lceil N/w\rceil,\quad b=0,\quad G=0,\quad
 \|E\|_F^2\le
 X\sum_{j=0}^{N-1}\big(F_k(j\bmod w)+2p_L\,\mathbf1_{j\bmod w\ne0}\big). \tag{2}
$$

Here $p_L=0$ for the true bit. It is also zero if the cap is large enough for every path over the first $k$ steps. Otherwise one can use

$$
 p_L=\min\bigg(1,\frac{2X+N}{L-(3/2)^k}\bigg)\qquad (L\ge 3X).
$$

Indeed each representative compared to a column starts on a complete period of length $2^k$. Under the uniform choice of row the first $k$ bits are fair independent bits by the parity bijection. For either arm the slope $R_i=3^{s_i}/2^i$ is a nonnegative martingale of mean one, where $s_i$ counts odd departures. The additive term in $T^i n-R_i n$ is between 0 and $(3/2)^i-1$ by induction. If the cap is crossed, the slope exceeds $(L-(3/2)^k)/(2X+N)$. Stopping the mean-one martingale on its first crossing gives the bound. Union bound both arms. An error is a single squared unit.

For $w=16$ and dyadic $X\ge512$ this achieves the requested rank $N/16$ and all the denominator and divisibility conditions. At $L\ge X\sqrt k$ the bound on the norm is $O(N/k^{1/4})$. The same construction works with $w=2^{o(k)}$ giving $o(N)$ norm for $L/X\to\infty$. It does **not** give the $N^{1/3}/2$ absolute bound in the [determinant test](../rigidity/hankel-precision.md). With all columns except the last kept exactly and the penultimate copied once, one loses just one dimension and obtains $O(\sqrt X/k^{1/4})$ norm. That is a different rank budget and does not pass the test either.

The construction may use representative labels. It has an entirely finite implementation for both box tests. The next bound makes the rank-one candidate independent of every label.

## 2. One family of smaller inputs controls the rank-one error

Fix $1\le h\le m\le \lfloor k/2\rfloor$. Let $D$ count shortcut steps through the $h$-th odd departure on the original input, including that departure. Define

$$
 \pi_{ht}=2^{-t}\binom{t-1}{h-1},\quad
 A_k(h,m)=\sum_{t=h}^{m}\pi_{ht}\,
   \frac{\#\{2^{k-t}\le a<2^{k-t+1}: f(2^h a-1)=0\}}{2^{k-t}}.
$$

Use the actual bit and the actual common cap. There are less than $2X/2^h$ such inputs even before weighting. All the inputs corresponding to $t>h$ are below $X$. Those with $t=h$ have total weight $2^{-h}$ and are individually smaller than the source with the same high digits.

Let $B_k=X^{-1}\#\{X\le x<2X:f(x)=0\}$. For the finite bits require $L\ge 8\cdot3^k$ for this octave. Then

$$
 |B_k-A_k(h,m)| \le
 \Pr\{\operatorname{Bin}(m,1/2)<h\}+
 \sum_{t=h}^{m}2^{-t}\!
 \sum_{\substack{0\le u<2^t\\D(u)=t}} F_{k-t}(T^t u+1). \tag{3}
$$

Here $D(u)=t$ is a finite test on the first $t$ parities, even when $u$ has already reached the trivial orbit. A repeated lap of the trivial orbit counts its actual odd departures. The condition $D(u)=t$ therefore means exactly $h-1$ odd departures in the first $t-1$ steps and an odd last step.

**Proof.** Condition on the low $t$ digits $u$ of $x=2^t a+u$. Write $b=T^t u$. On the selected cells,

$$
 T^t(2^t a+u)=3^h a+b,\qquad
 T^h(2^h a-1)=3^h a-1 .
$$

The second formula follows by following the initial all-odd string. The first is ordinary parity lifting. Also $0\le b<2\cdot3^h$ since
$b/3^h=u/2^t+\sum_{i<t,\ T^i u\ {\rm odd}}2^{i-t}3^{-s_{i+1}}$.
As $a$ ranges over its entire block, $3^h a-1$ traverses every residue modulo $2^{k-t}$ exactly once. Thus all but the displayed fraction of the two labels must agree. Both trajectories up to comparison use at most $k$ steps from initial inputs below $2X$, with $T^j z+1\le(3/2)^j(z+1)$, so the claimed cap suffices. Finally the discarded late stopping times have the binomial tail stated. This proves (3).

**A useful freedom.** One may replace $3^h a-1$ by $3^h a+c$ for *any* offset $-1\le c\le 2\cdot3^h$ and compare its actual label directly, using $F_{k-t}(b-c)$ in (3). All states stay inside the same cap because $a+2\le 4\cdot 2^{k-t}$, $t\ge h$, and the remaining clock is $k-t$. The offset may be optimized separately for each $t$, without a union bound. It can even depend on a high-bit block of $a$ if $s$ low bits of $a$ stay free. Use $F_s$ on such a block. Choosing $c$ after seeing *all* the digits of $a$ invalidates that proof. The offset $-1$ is useful because it gives an exact path from a smaller input with a specified climb.

## 3. A sufficient upper bound with relative error, for a specified matrix

Now take $m=\lfloor k/2\rfloor$, $h\to\infty$ with $h=o(k)$. Then (1) bounds the second term of (3) by $O(\sqrt{(h+1)/k})$, and the binomial tail is exponentially small in $k$. Let $\epsilon_k$ be the right side of (3). Use a common cap covering both octaves $k,k+1$. For $J$ the matrix of all ones, counting the multiplicity of an input gives

$$
 \boxed{\quad \|H_X(f)-J\|_F^2 \le XN
       (A_k+2A_{k+1}+\epsilon_k+2\epsilon_{k+1}).\quad} \tag{4}
$$

One may use different choices of $h,m$ on the two octaves. The second term only needs the small part of the next octave touched by $H_X$. The full second octave is a convenient upper bound.

**Why an $o(\sqrt{XN})$ norm now suffices.** This change of scale uses the *specified* candidate $J$. Use [Mazur's positive predecessor theorem as formalized in the public Lean project](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L7-L11). For every positive target prime to 3 a positive proportion of the prefix through $X$ reaches it, for every sufficiently large $X$. The constant depends on the target. From a failed start for either the true or boundedness assertion, halve to an odd value and take one odd shortcut. This gives a unit in the same bad component. Every positive predecessor fails the true bit in the first case, or exits every finite cap in the second. For the boundedness statement, omitted even steps change a bound by at most a factor two by [compare_steps](../lean/ATG/FiniteLabels.lean).

Suppose at least $\delta X$ starts through $X$ have zero label. Discard those below $\delta X/2$. Double each remaining start until it first lies in $[X,2X)$. Labels are unchanged since the extra steps are internal. Each output has at most $2+\lceil\log_2(2/\delta)\rceil$ antecedents, so at least $cX$ distinct zeroes occur, with $c>0$ independent of $X$. At least $cX/2-O(1)$ lie beyond $X+cX/2$. Each of these occurs at least $\min(N,\lfloor cX/2\rfloor)$ times in the matrix. This contradicts $\|H_X-J\|_F^2=o(XN)$ on any unbounded sequence.

**The cycle bit needs attention to the cap.** For this application choose $L\ge X^{700}$. One way to justify the cap uses [Mazur's logarithmic-time almost-boundedness manuscript, pp. 1–2](https://www.proofatlas.ai/papers/natural-density-log-time-collatz/Mazur_Natural_Density_Collatz_Orbits_in_Logarithmic_Time_v2.pdf). This input is separate from the Lean proof. For any function tending to infinity, all but a density-zero set of starts $n$ visit a point below that function in at most $436\ln n$ ordinary steps. Fix a hypothetical nontrivial cycle and a unit target on it. For each $j$, all starts through $j$ that eventually reach this cycle stay below some finite $M_j$ for their entire future. Take $M_j$ nondecreasing and at least $j$. Choose the cutoff function to be the largest $j$ with $M_j\le n$ for large $n$. It tends to infinity and need not be effective. Apart from $o(X)$ exceptions, the predecessors through $X$ therefore enter a permanently bounded tail after at most $436\ln X$ steps. Before that they stay below $X4^{436\ln X}<X^{700}$ for large $X$. Thus a positive proportion fail the cycle bit at this cap, even if unbounded orbits also exist. Apply the preceding doubling argument. With no clock theorem it suffices instead to require the error estimate uniformly in all sufficiently large caps at each selected $X$, since finitely many starts in that prefix reach the given cycle by finitely many paths.

Consequently, a construction proving $A_k+2A_{k+1}=o(1)$ on unbounded pairs of octaves in (4) would give the requested rank defect for the true bit by excluding every counterexample and hence making the table constant. For the stay bit it would imply boundedness. For the cycle bit it would exclude nontrivial cycles. The fixed candidate $J$ has rank one, dyadic denominator exponent zero and $G=0$ at arbitrary precision.

## 4. Where the construction stops

At $h=\lfloor\sqrt{k}\rfloor$ the smaller list saves a factor exponential in $\sqrt{k}$. It is a list of genuine labels. Neither its length nor the growth of the prescribed initial climb controls its bad fraction. Replacing all labels on the list by one without an estimate is invalid. A test on the first few odd steps cannot distinguish a change to the label at a low target whose predecessors use the same high paths. The next arithmetic test is whether almost every selected smaller input reaches a certified region, or exhibits another cap-safe witness, while keeping the weighted failure probability small. The $-1$ offset was selected for a reason specific to the positive shift. The analogous identity for $3x-1$ starts at $2^h a+1$. A proof insensitive to the direction of that shift must address the actual cycle through 5 there.

## 5. Exact tests and failure conditions

Run `python checks/anchors.py --check`. At $X=4096$, $N=128$, the copied blocks have width 16 and rank at most eight. The high cap used for the finite tests is $8\cdot3^{13}$. A planted label asks whether the trajectory avoids 5 and is evaluated through its true first visit or repeat, without a cap. The code checks the paths used for its comparison stay above 5. For odd shift $d\in\{-1,1,5\}$ the comparison uses $T_d^h(2^h a-d)=3^h a-d$.

| Bit | Copied-block squared error | All-ones squared error | Zero labels in first octave | Weighted failed references, multiplied by $X$, $h=2,m=6$ |
|---|---:|---:|---:|---:|
| $3x+1$ cycle | 0 | 0 | 0 | 0 |
| $3x+1$ stay | 0 | 0 | 0 | 0 |
| Avoid 5 in $3x+1$ | 46,890 | 492,806 | 3,850 | 3,430 |
| $3x-1$ cycle | 187,682 | 354,600 | 2,774 | 2,536 |
| $3x+5$ cycle | 117,393 | 448,597 | 3,506 | 3,113 |

For the $3x+1$ stay bit at $L=3X$, the copied-block squared error is 236,431 and the all-ones squared error is 207,273. All matrix entries here are counted with multiplicity. At these small samples the merger upper estimates can be very loose. In the high-cap $3x+1$ cycle test there are 3,548 failed balanced comparisons at $h=2$ even though every compared label agrees. An effective construction will need the actual common output after a missed merger or a way to pay for the failures with a further estimate.

For comparison with prior work, see [the arithmetic-progression literature note](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-634719f03e), found via Mali's local search, and [the Lean reduction from dense bounded starts](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Collatz/Ledger/MazurConsequences.lean). The contribution here is the explicit column approximation with a cap correction and the stopped comparison (3) applied to the full overlapping error (4). No claim of priority for the underlying density or synchronization statements.
