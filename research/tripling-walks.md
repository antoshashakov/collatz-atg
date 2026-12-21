# From 214 comparisons to the actual Hankel error

[Checked finite cover](../lean/ATG/Box214Cert.lean) · [Labels](../lean/ATG/Box214Labels.lean) · [Record horizon](../lean/ATG/RecordHorizon.lean) · [First failure](../lean/ATG/RecordFace214.lean) · [Replay](../checks/tripling_walks.py) · [Data](../evidence/tripling-walks.json) · [Handoff](handoffs/tripling-walks.json)

**Boundedness is open.** The comparison at issue is the one-profile purchase at $B=144k+10$ between $B$ and $U=9B-1$. All comparisons here are priced by $B$ and refer to the same cap. The [sparse version](../rigidity/profile-214.md) has an additional liveness test. A rank used to close all 214 cases while retaining eight *other* cases is a third setting.

There are three results. First, one finite cap suffices for every ordinary move in the one-profile argument. Second, a first unpaid disagreement exposes a literal exit record at a bounded distance, independent of $B$ and the cap. Third, one can form an explicit signed sum of gate differences whose value is exactly the small-record term in the upper bound. The first two results and the short record test are in Lean. The signed calculation is on paper with an integer replay.

## 1. One cap for the tree

Use the shortcut $T(2x)=x,\ T(2x+1)=3x+2$. Put $C=2985985,\ D=196609$. If $L\ge\max(4,CH)$ and a Boolean label $b$ satisfies
$$
 b(x)=b(Tx)\quad(1\le x\le L), \qquad
 b(B)=b(U)\quad(B<DH),
$$
then $b(n)=b(1)$ through $1\le n\le H$. This is `constant214`. It holds for both the stay label and the exit-or-reach-one label with their respective comparison premises. The ordinary law is needed only at the departure, even on a reversed edge. No comparison is made between different caps.

The grammar, tree and substitutions come from [OneFamilyReductionCore](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1/Collatz/Community/Ledger/OneFamilyReductionCore.lean) and [OneFamilyReduction](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1/Collatz/Community/Ledger/OneFamilyReduction.lean). The original global invariance hypothesis cannot be applied directly to these two labels. In the [adapted verifier](../lean/ATG/Box214Core.lean), charge the departures at actual height. Charge a use of the $4x+1$ law at its largest needed height and a profile crossing at $2187k+152=T^4 U$. The latter charge only encodes its price. The soundness proof uses the comparison itself at $B$, without assuming a meeting. The verifier composes costs, checks the tree and performs the descent. The powers of two and the $1\bmod4$ case have their own elementary descents.

At the **first disagreement** all cheaper comparisons hold, in the same label. Let $x\sim_k y$ mean connection by any finite chain of ordinary edges with departure in $[1,L]$, and earlier comparisons. The endpoints cannot be connected. Any endpoint $z$ with label different from $b(1)$ obeys
$$
       z\sim_k y,\quad y>0\quad\Longrightarrow\quad B<Dy.       \tag{1}
$$
Indeed, otherwise the first result applies with $H=y$, since all comparisons below $Dy$ are cheaper. This is `outside214`. In particular one can ask for agreement only at disconnected pairs where at least one endpoint passes (1) along its own path to **any** chosen clock or exits before then. The clocks can depend on the cap, buyer and arm. This implication and its consequences for both official steps are in `screen214_constant`, `stay_of_profile214` and `cycle_of_profile214`. For the stay label the exact number of erroneous cells after this test is the sum of their multiplicities at the remaining records above $H$, by `screen214_tail`.

The test itself has a genuine sparsity estimate at high caps. For $B\asymp A$ take a clock $t=\lfloor\log_2 A\rfloor$ on each arm. A cap $\gg A^2$ precludes a premature exit since $T^j z+1\le (z+1)(3/2)^j$. If $p$ odd departures occur then $T^t z\le 3^p(z/2^t+1)$ by expanding the affine formula. Thus passing forces $p\ge t/\log_2 3-O(1)$. Each arm has a fixed binary valuation of its *stride* (4), so each parity word has bounded multiplicity over this band by the complete binary parity bijection. The binomial tail leaves $O(A^{0.95})$ pairs. At $L\ge3X$ one can take $H\le\sqrt X$ for all sufficiently large $X$. This is a count of tests, with no assertion that the surviving comparisons hold.

## 2. A bounded clock for a genuine record

Write $p_j$ for the number of odd departures up to time $j$, $F_j=317p_j-200j$, and $K=81152=256\cdot317$. Use the stay label and assume all starts $1\le x<32768$ stay in this box. The latter is `SafeFloor L`, explicit in Lean. It holds at sufficiently large $L$ by the [finite check through 150,000](../evidence/cone-continuation.json). The two quantifiers in a cofinal argument permit that fixed lower bound on $L$.

**Fall estimate.** If the first $j$ departures are at least $32768$, $F_j\le0$ and $j\ge Ks$, then
$$
                      2^s T^j x\le x.                            \tag{2}
$$
For $c=98305/32768$, each odd step costs at most $c/2$ and each even step costs $1/2$. Use
$$
  (320/319)c^{200}\le2^{317},\qquad (320/319)^{256}\ge2 .
$$
Indeed $(2^s c^{p_j})^{317}\le(320/319)^j c^{200j}\le 2^{317j}$. These rational inequalities are checked by `high_power`. An actual exiting path cannot visit the protected interval on the way to that exit.

Let $\mathcal R_L$ consist of the positive odd inputs reaching a first exit with $F_j>0$ at each positive time up to and including the exit. At $0<a<2^s$ let $W_{L,s}(a)$ test oddness and strict positivity only up to $\min(Ks,\tau_L(a))$, where $\tau_L$ is first exit. Then with $d_L=1-b_L$ the exit bit,
$$
      \boxed{\mathbf1_{\mathcal R_L}(a)=W_{L,s}(a)d_L(a).}        \tag{3}
$$
A later failure on an exiting path would force $2^s\le a$ by (2). This is `record_factor`. The factor $W$ can be constructed with a logarithmic number of shortcuts per start, even when the stay test is expensive.

Now take a **first** failing comparison with $B<DH$. If $z$ is a bad arm, $0<z\le9B$, write $i$ for the last minimum of $F$ up to first exit from $z$. Its state $r=T^i z$ is a strict record by the [split theorem](../lean/ATG/RecordCut.lean). The path to it is internal. By (1), $B<Dr$, and (2) for $s=0$ gives $r\le z$. If $i\ge21K$ then
$$
                  2^{21}r\le z\le9B<9Dr<2^{21}r .
$$
Hence
$$
            i<1,704,192,\qquad B/D<r\le z,\qquad r\in\mathcal R_L . \tag{4}
$$
In particular a failure at this scale cannot be attributed only to a remote record at unknown depth.

For each arm form the finite list of $i<21K$ with the path internal before $i$, $F_i\le0$, $B/D<T^i z\le z$. Mark the arm if **one** listed address is in $\mathcal R_L$. A mark always implies an exit, since the marked address exits. At a first failure the bad arm must be marked by (4). Thus equality of the two marks at every disconnected comparison $B<DH$ suffices. Cofinal such $H$ gives `noDivergentOrbit` via `stay_of_localBalance214`. Filtering the addresses by (3) is exact. Nothing here bounds the time *from* a record to its possible future exit.

There is a further simplification on paper. Stop at $u=\min(21K,\tau_L(z))$. Only the **last minimum through $u$** needs a record test. In the bad case (4) shows it is the last minimum through first exit. In the good case no internally reached address can be a record. Even when an exit lies beyond $u$, this select-and-test rule has no false positives. The rule is needed only at a first failure, just as in the Lean proof with a list.

## 3. Signed coefficients for the remaining upper

Here is a different use of the same tree. It does **not** assume that any of the profile purchases hold. Give a walk one unit at $k$ for crossing $B\to U$, and minus one for the reverse direction. Use the full row before recursing. For an even input halve, and for $x>1$ in $1\bmod4$ take two shortcuts.

The [exact expansion](../checks/tripling_walks.py) finds 12,188 disjoint rows for $3\bmod4$. Their 768,663 steps after expanding ordinary identities include 18,822 comparison crossings. There are at most six crossings per row. At $x=a+st$ each intermediate vertex is below $Cx$, each buyer is below $Dx$, and the final vertex is at most $(118/123)x$. The last ratio is attained at $x=123$. For each inequality the script checks the constant term and the slope, so the claims include all $t\ge0$. The two elementary descent rows have at least this much shrinkage as well. The count and endpoint ratios supplement the Lean finite cover.

Define $A_{ak}$ as the total signed crossings along the recursive walk from $a$ down to 1. Only $O(1+\log a)$ entries with multiplicity are used. Under $L\ge CH$, $1\le a\le H$, set $\Delta_L(k)=d_L(B)-d_L(U)$. Telescoping *all* steps gives
$$
                       d_L(a)=\sum_k A_{ak}\Delta_L(k).           \tag{5}
$$
Ordinary moves vanish in the sum, and $d_L(1)=0$. In particular the coefficients are computed with no label queries. The same telescope holds for the complement of the exit-or-reach-one bit. Equation (3) and the bounds below concern the stay bit.

Take $s(a)=1+\lfloor\log_2 a\rfloor$, $W_L(a)=W_{L,s(a)}(a)$ and form
$$
 \lambda_{H,L}(k)=\sum_{\substack{1\le a\le H\\3\nmid a}}
              \frac{W_L(a)}a A_{ak}.
$$
For the harmonically weighted unit records this yields the **exact** identity
$$
 C_L^\times(H)=\sum_{\substack{a\le H,\ a\in\mathcal R_L\\3\nmid a}}\frac1a
             =\sum_{B<DH}\lambda_{H,L}(k)\Delta_L(k).           \tag{6}
$$
One may include the nonunits as well, giving the literal price in the [Lean implication](../lean/ATG/RecordPrice.lean). The output of (6) is nonnegative, even though each of the two factors on the right can have either sign.

For large $X=2^m$, $L\ge3X$ and $1\le H\le\sqrt X$, write $\Lambda$ for the fraction of **actual cells** with $m<\tau_L<\infty$. The [upper](cone-continuation.md#4-the-linear-cap-and-a-stronger-upper) and the [matching lower](two-ended.md) give
$$
 c\sum_k\lambda_{H,L}(k)\Delta_L(k)\le\Lambda
 \le C'\left(\sum_k\lambda_{H,L}(k)\Delta_L(k)
                 +H^{-\beta}+X^{-0.0345}\right),\qquad \beta=0.0691 . \tag{7}
$$
At $L\ge X^2$ delete the $X^{-0.0345}$ term and use **all** exits. That is the normalized squared Frobenius error of the rank-one all-ones approximation. At linear caps the same upper applies to the [rank $N/16$ integral construction](late.md#2-an-actual-integral-approximation). The estimates are on paper, including the cited mixed Fourier input. They do not prove that the main term goes to zero.

## 4. Uniform summability and an option with no cap in the coefficients

Put $\ell(a)=\lfloor 5\lfloor\log_2 a\rfloor/3\rfloor$. In the stated range no $a\le H$ can exit before $\ell(a)$ for large $X$, by $T^j a+1\le(a+1)(3/2)^j$. Thus $W_L$ is bounded by the fixed test $W_*(a)$ of oddness and strictness up to $\ell(a)$, with $a=1$ omitted in both sums. The [mixed count](record-cap.md#3-discarding-the-larger-origins) leaves $O(M^{1-\beta})$ candidates in $[M,2M)$. With just the first binary period use $0.05$ for this count exponent saving.

Let $\lambda_{H,*}$ use this shorter cap-independent test. Both coefficient vectors satisfy
$$
      \boxed{\sum_{B\ge Y}|\lambda(k)|\ll Y^{-\beta}}
                      \qquad (Y\ge1).                            \tag{8}
$$
Only $a\ge Y/D$ contribute. By geometric shrinkage there are $O(1+\log(Da/Y))$ crossings above $Y$ per such start. Sum the octave estimates from $Y/D$ upwards. The logarithm costs only a weighted geometric series. This bound controls the large **gates**. The ordinary tail estimate concerns large **records**. The infinite vectors obtained by summing over all starts with $W_*$, or with the uncapped test for $Ks(a)$ steps, are absolutely summable.

For a constant $\delta>0$ independent of the cap we also have
$$
 0\le \sum_k \lambda_{H,*}(k)\Delta_L(k)- C_L^\times(H)
             \ll (C_L^\times(H))^{1+\delta}.                       \tag{9}
$$
This removes the cap dependence of the coefficients while retaining a relative bound even at small positive price. To prove it, (5) reduces the difference to the harmonic sum of starts $a$ with a true exit and strictness up to $\ell(a)$, but without strictness through exit. Their last minimum occurs after $\ell(a)$ and gives a strict unit record $r$. We have $r\le a$ by (2).

Read the path backwards from $r$. It consists of $v$ complete odd gaps with partial sums $P_i\ge\kappa i$, $\kappa=317/200$. Set $\gamma=\log_2 3$, $A_i=3^i2^{-P_i}$. Then
$$
       a=(r-V_v)/A_v,\qquad V_v=\tfrac13\sum_{i=1}^v A_i
            \le C_\kappa=\frac{1}{3(2^{\kappa-\gamma}-1)} .
$$
The floor gives $r>2C_\kappa$, so $1/a\le2A_v/r$ and $v\ll\log a$. If $w$ odd departures occur through $\ell=\ell(a)$, then $v\ge w>\ell/\kappa$. The first $w-1$ forward gaps finish through $\ell$, whence
$$
 P_v-P_{v-w+1}\le\ell,\qquad 2(w-1)-\ell\gg v
$$
for all sufficiently large $a$. At one of the two indices the deviation $|P_i-2i|$ is therefore $\gg v$. The [uniform deviation estimate](cone-continuation.md#2-exponential-deviations-anywhere-on-the-path) bounds the total $A_v$ at this depth by $O(2^{-cv})$. Since $v\gg\log r$, summation costs $O(r^{-1-\delta})$ at each $r$ after restoring the factor $2/r$. Boundedly many small values can be included by changing the constant. Sum over $r$ and use $\sum u_i^{1+\delta}\le(\sum u_i)^{1+\delta}$ for nonnegative $u_i$. This proves (9).

Consequently (7) still holds, up to constants, with $\lambda_{H,*}$ throughout. A uniform upper for the *signed scalar* tending to zero on a cofinal sequence would give boundedness. Absolute summability makes fixed gates decisive. It supplies no such upper by itself. Taking absolute values and ignoring the low gates loses exactly the terms where a fixed exception can survive.

## 5. Reproduction and failed shortcuts

Run `python -B checks/tripling_walks.py --check` at the repository root, optionally adding `--sources PATH` for a local checkout of the pinned low-clocks revision. Two source hashes are checked before decoding. The script uses integer and rational arithmetic. The signed profiles use the shorter test $W_*$. At $H=65536$, 853 tested starts involve 706 gates with nonzero combined coefficient. The total variation before combining duplicate indices is $0.483025\ldots$ and after combining it is $0.480308\ldots$. At $H=1024$ there is no change at all. Aggregation alone gives little improvement in this test.

For a check where the result of (5) is nonzero take $a=113383$. The actual recursive walk stays within $L=146944682$. Here the only nonzero term comes from $B=9675370$ with positive sign. At $a=159487$, $L=290341898$ it instead comes from $B=12097450$ with negative sign and negative difference. These caps suffice for those specific walks. They do not pay for the universal theorem at those horizons.

The $3x-1$ bit of visiting 1 or crossing $10^9$, and the planted bit of visiting 5 or crossing $10^9$ under $3x+1$, already break the telescope at 7. For $3x+5$, divisibility by 5 breaks the asserted telescope at 31. The replay locates a specific failed ordinary edge each time. A modified map needs its own cover. Even for genuine $3x+1$, the finite examples with positive and negative differences rule out simply dropping one orientation.

Prior work found using Mali's literature tool includes the [sparse one-rank audit](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d614e20d60) and the [zero-cofactor issue](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-5c44cf22e4). The ledger tree is used here on all of its rows. No claim that each one is a live sparse purchase enters this argument.
