# A sharper error test for the width-16 construction

**Conditional paper implication.** Consider the specific matrix in [Compressing the actual overlapping columns, §1](../research/anchors.md). Assume the fixed-label pair law W (3), the positive predecessor theorem and, at small caps, either the clock estimate from Tao or a first-entrance estimate, all specified below. For the copied columns **any little-oh improvement** on the existing $O(N/k^{1/4})$ norm along any unbounded dyadic subsequence would give the corresponding official step. This includes independent cap choices $L\ge3X$ on that subsequence. Establishing the improvement is open.

[Finite replay](checks/copy_threshold.py) · [Counts](evidence/copy_threshold.json) · [Structured report](handoffs/copy-threshold.json) · [Determinant test](hankel-precision.md)

## 1. Construction, error and direct target

Let $T(2a)=a$ and $T(2a+1)=3a+2$. Use the true reaches-one bit or either [finite bit](hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). The bit $b_L$ records staying forever in $[1,L]$ and $c_L$ records reaching 1 or exiting. They are constant along every internal edge. Put $X=2^k$, $N=X/32$, $k\ge11$. For rows $X\le n<2X$, offsets $0\le j<N$, define

$$
 H_{n,j}=f(n+j),\quad Z_{n,j}=f(n+16\lfloor j/16\rfloor),\quad
 \eta^2=\|H-Z\|_F^2 .
$$

Here $\operatorname{rank} Z\le N/16$, $b=0$ for the dyadic denominator, and $G=0$ at every precision, including $q=4\log_2N+4$. The generic [ATG determinant argument](hankel-precision.md#1-two-determinant-tests), adapted from [ATG Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L516), asks for $\eta\le N^{1/3}/2$. The improved test here uses additional arithmetic of this particular $Z$.

**Proposition.** Under the inputs of §3, if

$$
 \liminf_{k\to\infty}\frac{k^{1/4}\eta}{N}=0,\tag{1}
$$

then the stay bit implies `noDivergentOrbit`, the cycle bit implies `noNontrivialCycle`, and the true bit implies both. The two finite tests can use different sequences. The cap estimate of §4 is unnecessary for the true bit. For the finite tests it can be omitted if at each selected $X$ the error bound is available for all sufficiently large caps, with the same bound, or if the caps are large enough to use the alternative clock hypothesis of §4.

**Exact uses.** The shortcut bound gives an ordinary bound by doubling, because every omitted value at an odd step is exactly twice the next shortcut value. An ordinary cycle avoiding 1 contains an odd number and gives a shortcut cycle avoiding 1. The standard decomposition of a bounded positive orbit into a transient and a periodic tail gives the full result from the two steps. In the reverse direction no nontrivial cycle makes $c_L$ identically 1. Boundedness of all starts allows choosing a possibly larger $L'$ covering all paths used by $H$, giving $b_{L'}=1$ there. Universal convergence makes the true matrix constant. Thus (1) would also give exact rank one with those cap choices. The [Lean targets](../lean/ATG/Targets.lean) cover exact rank defects. The present implication is a separate paper argument.

## 2. Two deterministic estimates

Let $D$ count changes between neighboring values of $f$ on the octave of integers $[X,2X)$, and $D_+$ the corresponding count on $[X,2X+N-2]$. Then

$$
 \frac N{64}D\le\eta^2\le \frac{120N}{16}D_+. \tag{2}
$$

For the lower bound, keep just the column $16u+1$ in each block and compare with $16u$. Each edge at $m$ with $X+N/4\le m<2X+N/2$ occurs at least $N/64$ times, as is seen by counting multiples $16u$ in $[0,N-1]\cap[m-2X+1,m-X]$. An omitted change at $X\le m<X+N/4$ forces a change at $2m$ or $2m+1$, since both endpoints double internally. These pairs are disjoint and beyond the octave. For the upper bound, telescope a comparison at distance $a$ into $a$ neighboring edges and sum $1+\cdots+15$. In particular $\eta^2<N/64$ forces constancy on this octave. A sparse isolated change deep inside the octave already costs order $N$ squared error.

For $1\le u<2$ put $g(u)=f(\lfloor Xu\rfloor)$. Normalize multiplication by 3 back to the octave by
$$
 R(u)=
 \begin{cases}
 3u/2 & u<4/3,\\
 3u/4 & u\ge4/3.
 \end{cases}
$$
This is a translation on the logarithmic circle with invariant probability $\mu(du)=du/(u\log 2)$, where $\log$ denotes natural logarithm. For $m\ge1$,
$$
 \|g-g\circ R^m\|_{L^1(\mu)}
 \le 128m\,\frac{D+1}{X}. \tag{3}
$$

For one step write $v=Xu$, take $a=4\lfloor v/4\rfloor+1$, and discard $|v-4X/3|\le8$. We have $a\in [X,2X)$, $|v-a|\le3$, $Ta=(3a+1)/2<3X$ even and $T^2a=(3a+1)/4$. Use $Ta$ on the first branch and $T^2a$ on the second. The chosen image is in the octave and within 6 of $\lfloor XR(u)\rfloor$. The bit at $a$ equals that at the chosen image. Thus a mismatch outside the discarded strip places $v$ within 4 of an input change or $XR(u)$ within 7 of an output change. The former costs length at most 8 per edge in the $v$ coordinate and the latter at most $2\cdot14/(3/4)$ per edge. Adding the length 16 strip and using $d\mu\le dv/(X\log 2)$ proves the one-step bound. Telescope using invariance. Choosing a generic odd number would miss the required divisibility on the second branch.

## 3. Explicit external inputs and prior work

1. **Positive predecessor density.** For a fixed positive target prime to 3 a positive lower natural density of starts reaches that target. See the [public Lean theorem `generalTarget_predecessors_positive_lower_density`](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L6-L9). We choose the target **odd** to avoid any ambiguity about skipped ordinary even states. A nontrivial cycle has an odd member prime to 3 after taking an odd step and then removing all twos. Starting with an unbounded orbit gives such an odd member by the same procedure.
2. **Fixed-label pair law.** The input is equation (3) of [*Two starting values and their arrival times*](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-94f0448673), with the hypotheses as restated in [the audit, §1 and erratum](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9426eb962d). We checked the use against the restatement. We have not independently verified the attached proof. Write $\gamma=\log_2 3$, $d=2-\gamma$, $\theta=\gamma/d$, $c_j=(4/3)^{\{\theta j\}}$, where braces take the fractional part. For a **fixed** binary $h$ invariant above a fixed cutoff, let $\rho$ be its natural density, whose existence is included in the input. Write $V_n(j)=\lfloor 2^{dn}c_j U\rfloor$ with $U$ uniform on an interval inside a fixed compact part of $(0,\infty)$ and of length bounded below. The only case needed, $j=\lfloor\sqrt n\rfloor$, is
$$
 \Pr[h(V_n(0))=1,\ h(V_n(j))=0]\longrightarrow
 \rho(1-\rho)(2\Phi(1)-1),\tag{4}
$$
   with $\Phi$ the standard normal distribution function. Varying intervals also follow by subsequence compactness and total variation continuity of the uniform law. The audit erratum restores the original $A>2$ condition in §15 after tracking the square root, and corrects two numerical diagnostics. The [criterion ledger and its two addenda](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9776958819) record the §§8–18 review and a second comparison source for the merger estimate W (7). These are manuscript-level inputs. The short-interval input in W §4 is stronger than [Tao (7.10)](https://arxiv.org/pdf/1909.03562v7#page=35). No assertion here uses the law with $h=b_L,c_L$ varying with $X$.
3. **Optional first-entrance alternative.** For integer dyadics $2\le R\le Y$, start uniformly in $[Y,2Y)$ and write $\tau_R$ for the first time at or below $R$. Let $\nu_*=1-H_2(\log_3 2)>0$, where $H_2$ is binary entropy. We use only this consequence of [the uniform first-entrance manuscript, §1 (1)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72), for $0<\epsilon<\nu_*$ and arbitrary integer $B\subset(R/2,R]$,
$$
 \Pr[\tau_R<\infty,\ T^{\tau_R}(y)\in B]
 \le C_\epsilon R^\epsilon\left(R^{-\nu_*}+|B|/R\right). \tag{5}
$$
   The full statement includes late arrivals as exceptions, so it implies (5). It is a paper input.

The sharp one-pair and aggregate criteria in [the ledger](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9776958819) concern fixed labels on specific affine pairs or an aggregate over scales. The present argument uses the width-16 copy on *all* overlapping windows, one unbounded sequence and either finite label, with a separate treatment of the caps. Mali's literature searches `Collatz concentration first passage natural density` and `Collatz synchronization arithmetic progression` used the public metadata fallback. Those matches alone cannot justify (4) or (5).

## 4. Avoiding any uniformity claim for moving labels

**Cap lemma.** Let $A$ be a fixed positive target with bounded forward orbit. Uniformly for $L\ge3Y$, a uniform integer $y\in[Y,2Y)$ satisfies
$$
 \Pr[y\text{ hits }A,\ \sup_{t\ge0}T^t y>L]
 \le C Y/L+o(1). \tag{6}
$$
Here $Y$ is dyadic.

**First proof, using only a public analytic input.** Apply the [one-letter renewal comparison, §6 (7) with sharper accounting](../atg/linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test) to the indicator of the event in (6). It is unchanged on internal edges for all large caps. Indeed any earlier hit of $A$ already leaves a bounded future, and deleting an initial value at most $L$ cannot change an overflow event. For fixed $v$, this indicator vanishes below $2^{v+1}$ once $Y$ is sufficiently large by finiteness of those bounded trajectories. For $u=\log_2Y\ge2v$ and $L\ge4Y$ the improved (7) gives $O(v^{-2}+Y/L)$, choosing error exponent 3. Let $v$ grow slowly, or first take a limsup after subtracting the uniform cap term. The range $3Y\le L<4Y$ is immediate on increasing $C$. Only [the short clock estimate](../atg/tao-clock.md), based on [Tao, Proposition 7.3](https://arxiv.org/pdf/1909.03562v7#page=35), is needed in this proof. It avoids both (5) and the stronger manuscript estimate for linear numbers of prescribed odd steps. The weaker square-root version of (7) already gives enough for §5 with $2^{-s/2}$ in place of $2^{-s}$.

**Second proof, using (5).**

Choose a dyadic $H_0(Y)\to\infty$ so slowly that $H_0\le\log_2Y$ and every start at most $H_0$ hitting $A$ stays at most $Y$ forever. This is possible because each fixed finite set of such starts has finite maximum. A path hitting $A$ after a visit to that set is therefore safe from the time of the visit. For large $Y$, $H_0>A$, so arrival at $A$ itself counts as a visit.

Drop from scale $R$ to $R'=\max(H_0,2^{\lfloor0.9\log_2 R\rfloor})$, starting with $R=Y$ and continuing until $H_0$. The first stage starts from $y$ itself. Each subsequent stage starts at the **first** entrance into $(R/2,R]$, since $T x\ge x/2$. If a stage already lies at or below its next target, it is done. In each stage charge as exceptional any start for which the next $r=\log_2R$ steps cross $L$ or fail to visit a value at most $R'$.

Among all integers $1\le z\le2R$, the exceptional fraction is
$$
 O(R/L+R^{-\nu}) \tag{7}
$$
for some fixed $\nu>0$. The first $r$ parity bits are uniform by the parity bijection. For $s_i$ odd departures through $i$ steps,
$$
 T^i z\le 2R\,3^{s_i}/2^i+(3/2)^i,\qquad i\le r .
$$
The first factor $3^{s_i}/2^i$ is a mean-one nonnegative martingale, so crossing $L$ costs at most $2R/(L-(3/2)^r)$. If $s_r\le0.54r$ then $T^r z\le2R^{0.54\gamma}+R^{\gamma-1}<R'$ eventually, as $0.54\gamma<0.9$. The binomial tail has probability at most $\exp(-2(0.04)^2r)$, proving (7).

For the first stage this costs $O(Y/L+Y^{-\nu})$. Thereafter $R\le Y^{0.9}$ and $R/L\le R^{-1/9}/3$. Restrict (7) to $(R/2,R]$, decreasing $\nu$ if needed. The exceptional set has size $O(R^{1-\nu})$. Apply (5) **from the original octave** to each such set, with fixed $\epsilon<\min(\nu,\nu_*)/2$. The sum is $o(1)$ by a geometric series over distinct dyadics above $H_0$. On all surviving paths that hit $A$, the last stage enters the safe set. This proves (6). We never multiply per-stage distortion factors or resample residues at a stopping time.

**Alternative large cap.** For $L\ge X^{700}$, [Mazur's logarithmic-time manuscript, Theorem 1.1](https://www.proofatlas.ai/papers/natural-density-log-time-collatz/Mazur_Natural_Density_Collatz_Orbits_in_Logarithmic_Time_v2.pdf) gives the needed $o(1)$ in place of (6), without (5). Use a slowly growing cutoff defined by the same finite maxima at each start size. All but density zero enter below it within $436\log y$ ordinary steps. Up to that point the crude bound $y4^{436\log y}<X^{700}$ holds for $y\le 2X$ and large $X$. If all sufficiently large caps are allowed for each chosen octave, simply cover the finitely many bounded trajectories in question there.

## 5. Proof of the proposition

Suppose the relevant official assertion fails. Take the **fixed** disjoint sets $A$ of starts hitting 1 and $B$ of starts hitting a chosen odd unit on a nontrivial cycle or on an unbounded orbit, as appropriate. For failure of the true bit use either alternative. Invariance above a fixed cutoff holds for $A,B,A\cup B$. Their densities are $a,b,a+b$ with $a,b>0$ by the first two inputs. Subtract the event in (4) for the union from the sum for the two individual sets. The cross event, one address in $A$ and the other in $B$ in either order, has limiting probability

$$
 \ell=2ab(2\Phi(1)-1)>0. \tag{8}
$$

Fix a nonnegative integer $s$ and set $Y=2^{-s}X$, $n=\lfloor(\log_2Y)/d\rfloor$, $j=\lfloor\sqrt n\rfloor$. For $V$ uniform on $[1,4/3]$ take $U=YV/2^{dn}$ in (4). Its interval meets the stated compactness and length conditions. The addresses are $\lfloor YV\rfloor,\lfloor Yc_jV\rfloor$, both in the octave starting at $Y$ almost surely. Each atom in either marginal has probability at most $3/Y$.

On the cross event the actual two bits disagree, except possibly when an address bound for a bounded target crosses $L$. Indeed a bounded-target start whose path stays internal has the required label, and an unbounded orbit exits every finite cap. By (6) and a union bound, actual disagreement has probability at least $\ell-O(2^{-s})-o(1)$. Choose $s$ fixed large enough to keep this above $\ell/2$ eventually. This is the reason for working a fixed number of octaves lower.

For either $u=V$ or $u=c_jV$, internal doubling gives
$$
 f(\lfloor Yu\rfloor)=f(2^s\lfloor Yu\rfloor).
$$
The latter address and $\lfloor Xu\rfloor$ differ by less than $2^s$ within the same octave. Their bits differ with probability at most $3\cdot2^s D/X$ by the density bound on $u$ and a union over changed edges. Finally
$$
 c_j=3^{j+\lfloor\theta j\rfloor}/4^{\lfloor\theta j\rfloor},\qquad
 c_j V=R^{j+\lfloor\theta j\rfloor}V,
$$
since $1\le c_jV<16/9$ almost surely. The exponent is $O(\sqrt k)$. Apply (3), noting that the law of $V$ has bounded density relative to $\mu$. Thus
$$
 0<\ell/2\le C(\sqrt k+2^s)(D+1)/X .
$$
For all sufficiently large $k$ this forces $D\gg_{A,B}X/\sqrt k$, and (2) gives $\eta\gg_{A,B}N/k^{1/4}$. This contradicts (1).

## 6. Constructive implication for missed mergers

Draw a uniform row and offset. Let $M_k$ be the event that its comparison has not merged by $k$ shortcut steps with the same odd count. Discard comparisons with an exit in either prefix. Call $S_k$ the conditional probability of different labels **given a missed merger with both prefixes internal**, setting it to zero on an empty event. Then
$$
 \frac{\eta^2}{XN}\le S_k\Pr(M_k)+O(X/L).
$$
The cap term is absent for the true bit. For finite labels it follows directly from the two prefix martingales in [the construction, (2)](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once), as $L\ge3X$. Under the synchronization estimate used there, $\Pr(M_k)=O(k^{-1/2})$. Consequently for $L/(X\sqrt k)\to\infty$ it suffices that $S_k=o(1)$ on **one** unbounded sequence. For example one can try $L=X^2$. Under failure the actual mismatches occupy a positive fraction of missed comparisons, however small the target-dependent constant. This identifies a conditional probability that must be controlled. An extra logarithmic saving there would suffice. The positive-shift arithmetic appears in (3), in the positive predecessor theorem and in W, and it still has to enter an upper bound on $S_k$.

**Cost and controls.** Compute both finite bits by a traversal of the cap graph in $O(L)$ word operations and space. For each of the 15 shifts, sum the bit differences over rows for the first block, then slide the range by 16 at a time. This costs $O(16X)$ rather than materializing $XN$ entries. To split every comparison by the first $k$ steps, precompute the maximum, endpoint and odd count of all relevant starts in $O(Xk)$ arithmetic operations on $O(k+\log L)$-bit integers. A common endpoint with equal final odd counts detects every earlier balanced merger and conversely. A trajectory passing a planted defect before merging must be treated separately, just like a cap hit.

At $X=4096$ there are $524{,}288$ entries and at most 8 independent copied columns. The replay gives the following exact split.

| Dynamics and label | $L$ | $\eta^2$ | Internal missed comparisons | Unequal among internal misses | Unequal with prefix exit or plant |
|---|---:|---:|---:|---:|---:|
| $+1$, stay | $3X$ | 236431 | 167322 | 20299 | 216132 |
| $+1$, stay | $64X$ | 17744 | 443320 | 14968 | 2776 |
| $+1$, cycle | $3X$ | 0 | 167322 | 0 | 0 |
| $+1$, avoid 3 | none | 240 | 445936 | 0 | 240 |
| $+1$, avoid 5 | none | 46890 | 445936 | 46890 | 0 |
| $-1$, cycle | $64X$ | 190477 | 444048 | 189242 | 1235 |
| $+5$, cycle | $64X$ | 126048 | 466400 | 123736 | 2312 |

The [integer replay](checks/copy_threshold.py) checks (2), integrated one-step discrepancies by an exact common refinement and the decomposition of disagreements into exit and surviving comparisons. It includes $3x-1$, $3x+5$, and labels avoiding 3 or 5 under the ordinary shortcut. The latter two satisfy the internal law away from one fixed defect. Avoiding 3 has only one exceptional start per octave because an odd image is prime to 3. It has no positive-density second target. Avoiding 5 has two positive-density classes, since the disjoint hitting sets of 5 and 21 are positive by the predecessor theorem. A method that entirely ignores behavior near the fixed defect cannot distinguish this control. The displayed lower theorem applies to the original dynamics with the stated inputs. It asserts no pair law for the signed or shifted controls.
