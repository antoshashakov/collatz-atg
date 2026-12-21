# A finite linear program for the weighted escape mass

**Boundedness only. Paper result.** The program is free to choose every value of a signed trit-periodic function. It outputs an upper bound for the missing mass in the [positive harmonic trace](../inverse/harmonic-trace.md). The bound converges to the exact mass. Finding witnesses with costs tending to zero remains open.

## 1. The upper bound

For $U(x)=(3x+1)/2^{e(x)}$ on odd positive integers, $e(x)=v_2(3x+1)$, let $w(x)=3x/(3x+1)$, $W(x)=\prod_{i\ge0} w(U^i x)$, allowing zero. Write $W(2x)=W(x)$. Put
$$
 A g(y)=\sum_{b\ge1,\ 2^b y\equiv 1\bmod 3}
     \frac3{2^b}g\big((2^b y-1)/3\big),\qquad \rho_j=A^j1.
$$
When the input period is $3^r$, the output period divides $3^{r+1}$. These are trit functions on **all** residue classes. Denote their arithmetic means by $\langle\cdot\rangle$. The map preserves means since each exponent $b$ selects a third of the residues and the new argument is uniform on the shorter ring.

Use the constants of [the positive trace, (1)–(3)](../inverse/harmonic-trace.md),
$$
 c=\tfrac12\ln(4/3),\qquad
 K=\lim_j\sum_{y>0\ \mathrm{odd}}\frac{\rho_j(y)}{y(3y+1)},
 \qquad \delta=c-K\ge0 .
$$
For $n\ge2$, $Q=3^n$, take **any real function** $g$ of period $Q/3$ with $\langle g\rangle=1$. Write $h=Ag-g$ and minimize
$$
 B_n(g)=
 \sum_{\substack{1\le x<Q\\ x\ {\rm odd}}}\frac{h(x)_+}{x}
          +2n^2\,\langle |h|\rangle,\qquad
 b_n=\inf_{\langle g\rangle=1}B_n(g).                              \tag{1}
$$
Here $s_+=\max(s,0)$. The first part looks only at odd representatives in the lower half of a full period on odd inputs. The second is an unweighted penalty. There are no orbit values in the linear program. Its coefficients are rational. Sum $b=1,\ldots,2Q/3$ in $A$ and multiply by $(1-2^{-2Q/3})^{-1}$, using $2^{2Q/3}\equiv1\bmod Q$.

The result is
$$
 \boxed{\qquad
      \delta\le b_n\text{ for all sufficiently large }n,\qquad
      \lim_{n\to\infty} b_n=\delta .
       \qquad}                                                   \tag{2}
$$
In particular, **any** sequence of signed trial functions at arbitrarily large depths with costs approaching zero gives boundedness. Indeed [the uniform upper on late exits](../inverse/harmonic-trace.md#4-upper-estimate-on-the-true-cap-error) bounds their limiting squared fraction by $O(\delta)$, and the [Lean criterion](../research/late.md) then applies. The [integral rank-$N/16$ prefix approximation](../research/late.md#2-an-actual-integral-approximation) changes this fraction by a vanishing error and has zero denominator and divisible-error exponents. The implication covers all caps $L\ge3\cdot2^k$ in the matrix test. It does not require excluding other cycles.

The proof of the upper uses an exact identity valid for every **fixed** trit-periodic $g$ with no normalization,
$$
 \boxed{\quad \sum_{x>0\ {\rm odd}}
             (Ag-g)(x)\frac{W(x)}x
           = \delta\,\langle g\rangle .\quad}                      \tag{3}
$$
The sum is in increasing order. A uniform bound on its tail is what allows the trial function and period in (1) to vary. The sharpness of (2) uses the [signed-source construction](../rigidity/alternating-trace.md#2-every-positive-extension-and-a-summable-signed-source).

## 2. A short entropy proof of the clock comparison used here

The arithmetic inputs behind this argument are in [Principia n-11bdcbd5b3, §2](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11bdcbd5b3) and [*Syracuse offsets at the entropy threshold*, Theorems 1–2](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=1). We only need a sublinear number of extra trits, and include the proof retaining the exact total clock. This avoids using a fixed-margin estimate as an additional assumption. See also the [Tao-based argument](tao-clock.md) for logarithmic extra precision.

Take independent $G_i$ with $\Pr(G_i=b)=2^{-b}$ for $b\ge1$, $s_i=\sum_{j\le i}G_j$, $V_r=\sum_{i\le r}3^{i-1}2^{-s_i}$ and $\gamma=\log_2 3$. Work in bits. Let
$$
 d(r,k)=\gamma-H\big(\text{trit }k\text{ of }V_r\mid
                  V_r\bmod3^{k-1},s_r\big),
$$
where trit 1 is the units digit. For each fixed $C,A'>0$, the total variation error in replacing trits $r+1,\ldots,r+l$ by fresh uniform trits, keeping the bottom $r$ and $s_r$, is
$$
       O_{C,A'}(r^{-A'})\qquad(0\le l\le C\sqrt r).                \tag{4}
$$

First,
$$
 \sum_{i\le k}d(r,i)=O(\log(2r))
       \quad\text{when }\gamma k\le1.7r.                          \tag{5}
$$
To see this, $P=2^{s_r}V_r$ together with $s_r$ determines the whole word. Successively remove the last term and take the 2-adic valuation to recover the preceding gap sums. The entropy of the word is $2r$. Given the clock, the trits through $k$ determine $P\bmod3^k$. The clock itself costs $O(\log(2r))$ bits. At clock $p$ the quotient $\lfloor P/3^k\rfloor$ costs at most
$$
 (p-\gamma k)_+ +\log_2(1+\mathbb E[V_r\mid s_r=p])+\log_2 e
$$
bits by the geometric entropy bound for a nonnegative integer of specified mean. This bound follows from comparison to a geometric law of the same mean. The second term averages to $O(\log(2r))$ since $\mathbb EV_r=r/3$. The first averages to $2r-\gamma k+O(1)$ by the exponential lower tail for $s_r$. Subtract from $2r$ and apply the entropy chain rule to get (5).

If $1\le a<\min(r,k)$, splitting off $a$ gaps and conditioning on their full word gives $d(r,k)\le d(r-a,k-a)$. Exposing just the two clocks and each summand's lower trits in
$$
 V_r=V_a+3^a2^{-s_a}V'_{r-a}
$$
also gives
$$
 d(r,k)\le C_0 d(a,k)\,d(r-a,k-a).                                 \tag{6}
$$
Indeed the conditional trit is the sum modulo 3 of two independent trits, up to a known carry and a unit multiplication. For a law $p$ on three points its deficit is comparable to $\|p-\mathbf u\|_2^2$, by Pinsker's inequality and $\log z\le z-1$ in natural logs, with $\mathbf u$ uniform. Convolution multiplies deficits up to a constant because $p*q-\mathbf u=(p-\mathbf u)*(q-\mathbf u)$. The two sets of conditioned summand data were independent. Averaging the product thus gives (6). All additional conditioning was on information sufficient to determine the original clock and lower trits.

Take $a_0=\lfloor0.95r\rfloor$, $J=\lfloor0.02r\rfloor$, $r'=r-a_0-J$, $k=r+l$. In (6) average over $a=a_0+j$ for $0\le j\le J$. By the first inequality the first factor is at most $d(a_0,k-j)$ and the second is at most $d(r',r'+l)$. As $\gamma k\le1.7a_0$ eventually, (5) yields
$$
 d(r,r+l)\ll\frac{\log r}r\,d(r',r'+l).
$$
For each fixed number of iterations the same margin holds once $r$ is large, since $l=O_C(\sqrt r)$. Iterate as often as required, sum over the indicated digits and use Pinsker. This proves (4). It also gives
$$
 \langle|\rho_{r+1}-\rho_r|\rangle\ll_{A'}r^{-A'} .                  \tag{7}
$$
Indeed the last gap adds $3^r2^{-s_r-G_{r+1}}$. A uniform replacement trit stays uniform under this translation, while the bottom $r$ trits are unchanged.

## 3. Uniform signed tails with trit periods up to $3^{\sqrt k}$

Let $Y=2^k$, $Q=3^n$, $n\le\sqrt k$. For any real function $h$ of this period with $\langle h\rangle=0$,
$$
 \sup_{Y\le Z\le2Y}
 \left|\sum_{\substack{Y\le x<Z\\x\ {\rm odd}}}h(x)W(x)/x\right|
 \ll_{A'} k^{-A'}\langle|h|\rangle
 \qquad(A'>0).                                                   \tag{8}
$$
The factor is the mean absolute value, even for large signed coefficients.

It suffices to compare the partial sums of $W$ over any two odd progressions $x\equiv c,c'\pmod{2Q}$ on the indicated intervals, up to error $O_{A'}(k^{-A'}Y/Q)$. Indeed sum the comparisons against $h$ using zero mean and apply partial summation. Take $1\le c,c'<2Q$ odd. Read $r=\lfloor k/8\rfloor$ odd steps from an odd input. A specified forward gap word with sum $p$ selects one odd residue modulo $2^{p+1}$, by [parity lifting](aligned-network.md). Hence on either progression the number of inputs with this word is
$$
 (Z-Y)2^{-p}/(2Q)+O(1).
$$
Discard $p>\lfloor k/2\rfloor$. This costs an exponentially small fraction of $Y/Q$, plus $O(2^{k/2})$ rounding, by the geometric tail for the total clock and the count of retained words. The clock condition itself is determined by the first $\lfloor k/2\rfloor+1$ binary digits.

At a retained word, reversing its gaps gives a sample of $(V_r,p)$ with the same independent gap probabilities. The endpoints form an odd progression of step $2\cdot 3^r Q$ with residue
$$
        V_r +3^r2^{-p}c \pmod {3^r Q}.
$$
For a comparison after resampling in (4), the second term only translates the upper $n$ trits. Hence the joint laws of the residue and $p$ for the two input progressions differ by $O_{A'}(k^{-A'})$ in total variation. Couple to equality outside this error. Given the same residue and clock, the two terminal progressions differ in at most $O(1)$ endpoints. In fact they arise by intersecting the same progression with intervals
$$
   \big[3^r2^{-p}Y+V_r,\ 3^r2^{-p}Z+V_r\big)
$$
using possibly different real offsets $0<V_r\le (3/2)^r$. For each word the residue and the interval characterize the terminal set exactly, since the preimage progression has step $2^{p+1}Q$. In the coupled average one can multiply those terminal sums by $2^p$, compensating for the word probability. Thus endpoint losses cost at most $O(2^{k/2})$ and unmatched words cost $O_{A'}(k^{-A'}Y/Q+2^{k/2})$. Finally the weight accumulated before the terminal point differs from one by at most $O(k2^{-k/2})$, since every intermediate value is at least $Y/2^p$. The remaining weights on matched points agree. This proves (8).

## 4. Exact flux and the finite upper

The mean in [the positive trace, (9)](../inverse/harmonic-trace.md#3-the-variation-and-the-exact-missing-mass) gives
$$
 \lim_{s\downarrow0}s\sum_{x>0\ {\rm odd}}\frac{W(x)}{x^{1+s}}
       =\frac{\delta}{2c}.                                      \tag{9}
$$
Indeed write $H(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}W(x)$. The cited limit of means on $[V,2V]$ is $\delta/c$, so the means on $[0,V]$ have that limit by dyadic subdivision. Its Abel mean $(s\ln2)\int_0^\infty 2^{-sv}H(v)\,dv$ has the same limit by integration by parts. Integrating each summand over $[\log_2 x-1,\log_2 x]$ contributes $s(2^{1+s}-1)x^{-1-s}/(1+s)$ up to the harmless first endpoint. Removing initial powers of two gives the factor $1/2$ in (9). By (8), inserting any fixed trit-periodic multiplier in (9) multiplies the limit by its mean.

For a fixed gap $b$, using $y=Ux$ gives
$$
 \lim_{s\downarrow0}s\sum_{e(x)=b}
           g(x)W(x)x^{-1-s}
    = 2^{-b}\langle g\rangle\delta/(2c).
$$
Indeed $W(x)/x=(3/2^b)W(y)/y$. The induced multiplier on positive odds $y$ is
$\mathbf1_{2^b y\equiv1\bmod3}g((2^b y-1)/3)$ of mean $\langle g\rangle/3$. For each fixed $b$ the ratio $x/y$ stays between positive constants, so the change from $x^{-s}$ to $y^{-s}$ is harmless.

For $s>0$ use absolute convergence to reindex the transfer,
$$
 \sum_{x>0\ {\rm odd}}\frac{(Ag-g)(x)W(x)}{x^{1+s}}
   =\sum_{x>0\ {\rm odd}}\frac{g(x)W(x)}{x^{1+s}}
         \big[(2^{e(x)}/3)^s w(x)^s-1\big].                      \tag{10}
$$
Replacing $w(x)^s$ by 1 costs $O_g(s)$ since $1-w(x)^s\le s/(3x)$ and $2^{e(x)}\le3x+1$. Each gap $b$ is one odd residue class modulo $2^{b+1}$ with first positive member at least $(2^b-1)/3$. Hence for $0<s\le1$ the absolute contribution of that gap after replacement is $O_g((1+b)2^{-b})$, by the integral test and the mean value theorem. Taking the limit in (10), the left tends to its ordinary sum by (8) and partial summation. On the right use the fixed-gap limit and
$$
 \sum_{b\ge1}2^{-b}\ln(2^b/3)=2c .
$$
This proves (3).

Apply (3) to (1). From $Q$ inclusive to below $2^{n^2}$, each full block $aQ\le x<(a+1)Q$ with $a\ge1$ costs at most $\langle|h|\rangle/a$, also for a partial block by positivity. This costs at most $(1+n^2\ln2)\langle|h|\rangle$ in all. From $2^{n^2}$ on, (8) gives $O(n^{-2})\langle|h|\rangle$ by summing with $A'=2$. On the first block use $0\le W\le1$. These inequalities prove the upper in (2) for every sufficiently large $n$, uniformly in the chosen $g$.

## 5. A construction giving the exact limiting cost

Set $L=\lfloor n/2\rfloor$. One feasible choice is
$$
 g_n=\frac1L\sum_{j=n-L}^{n-1}\rho_j,\qquad
 h_n=\frac{\rho_n-\rho_{n-L}}L.
$$
The penalty in (1) tends to zero by (7), even with any fixed power of $n$ in place of $n^2$. By [the exact slope, (11)](../inverse/harmonic-trace.md#5-a-one-period-formulation-and-an-exact-balance), the signed sum of $h_n(x)/x$ on the first block tends to $\delta$. The remaining signed periods cost $O(\langle|h_n|\rangle)$ by grouping blocks of $2Q$ consecutive integers and subtracting a common reciprocal at each block. It remains to justify **discarding negative coefficients**.

Use [the signed-source decomposition and class signs, (4)–(5)](../rigidity/alternating-trace.md#3-sign-after-grouping-including-bounded-components). In the notation there let $c_j$ be $(\rho_{j+1}-\rho_j)/x$ on positive odds $x\le3^{j+1}$, extended by zero elsewhere. Replacing $h_n(x)/x$ on the first block by $L^{-1}\sum_{j=n-L}^{n-1}c_j$ costs $o(1)$ in the sum of absolute values. Indeed for $x>3^{j+1}$ use the same full-period bound on each octave as in §4 with (7). Even $O(n)$ octaves cost $o(1)$ uniformly in these $j$.

For completeness, the cited decomposition has absolutely summable signed sources $u_i(x)$ whose contribution at date $j\ge i$ is
$$
     u_i(x) W_{j-i}(x)\,\mathbf e_{U^{j-i}x},
 \qquad W_d(x)=\prod_{l<d}w(U^l x).
$$
Bounded paths contribute vanishing norm in this average. In any escaping class $C$ choose a common ray and write $\sigma_{C,n}$ for the uniform probability measure on its dates $n-L,\ldots,n-1$. Each fixed source in that class contributes
$u_i(x) W(x)\sigma_{C,n}+o(1)$ in the sum of absolute values, since after its meeting it differs only by a fixed date shift, and $W_d(x)\to W(x)$. The cited sign argument gives $\sum_{i,x\in C}u_i(x)W(x)=\delta_C\ge0$. Summing over all sources is justified by absolute summability. Thus the averaged vector is within $o(1)$ of the nonnegative measure $\sum_C\delta_C\sigma_{C,n}$. Its negative part tends to zero. This proves $\lim B_n(g_n)=\delta$ and completes (2).

This construction is sharp but still carries every persistent escape component through its missing mass. A different feasible family with $B_n(g)\to0$ would force the desired conclusion without a rate assumption on the positive trace.

## 6. Dual upper and individual arithmetic

Put $m=Q/3$, reduce all arguments modulo $Q$ and take representatives $0,\ldots,Q-1$. The dual problem is to maximize a scalar $\lambda$ over real vectors $z$ satisfying
$$
 \begin{aligned}
  \sum_{b\ge1}2^{-b}z((3x+1)2^{-b})-
      \tfrac13\sum_{j=0}^2 z(x+jm)&=\lambda
                      &&(0\le x<m),\\
           z&=u+v,\qquad |u|\le 2n^2,\\
           0\le v(x)&\le Q/x &&(x\text{ odd}),\\
           v(x)&=0 &&(x\text{ even, including }0).
 \end{aligned}                                                   \tag{11}
$$
Its optimum equals $b_n$. In fact (1) is the supremum of $\langle(Ag-g)z\rangle$ over that box. Changing variables in the mean gives the first line in (11) as the adjoint of $g\mapsto Ag-g$. The mean constraint on signed $g$ thus gives precisely the constant right side. Finite linear programming duality applies, or equality can be checked directly for any pair of matching feasible solutions.

One admissible choice at sufficiently large $n$ is
$$
        \lambda=\delta,\qquad v(x)=QW(x)/x \quad (x\text{ odd}).
$$
Indeed (3) and the absolute tail bounds used for (1) show that the difference between $\delta\langle g\rangle$ and $\langle (Ag-g)v\rangle$ has magnitude at most $2n^2\langle |Ag-g|\rangle$ for every $g$. It is therefore a well-defined linear functional on the image of the difference operator. Extend it to the entire finite-dimensional space preserving its norm, which supplies the required $u$.

Conversely every feasible solution of (11) with $\lambda\ge0$ satisfies, on odd $0<x<m$,
$$
 d(x)=w(x)d(Ux)+O(n^2x/Q),\qquad d(x)=xv(x)/Q\in[0,1].              \tag{12}
$$
Indeed $\lambda=O(n^2)$ by the trial $g=1$. Write $e=e(x)$. At $b<e$ the representative of $(3x+1)2^{-b}$ is even, and at $b=e$ it is the actual $Ux$. For $b>e$ the representative $y$ satisfies $2^{b-e} y=Ux+kQ$ with $k\ge1$. Hence $2^{-b}v(y)\le 2^{-e}$. Use this for the next $\lceil\log_2 Q\rceil$ gaps, then bound $v$ by $Q$ and sum geometrically. The two other lifts in the average cost $O(1)$ for $v$. Rearranging proves (12). In particular at each fixed bounded start $d(x)=O_x(n^2/Q)$, by iteration up to and around the terminal cycle, whose weight product is less than one.

The dual makes the unknown arithmetic visible. Any upper ruling out large nonnegative drift must handle solutions whose odd coordinates are allowed to grow like $Q/x$ even though the other coordinates cost at most $2n^2$. The estimate on a fixed bounded start does not control a moving one.

### Free choice of a stopping date

One may strengthen (1) further. For each odd $x<Q$ choose any finite number $t_x$ of odd steps and set $z_x=U^{t_x}x$. Replace the first term by
$$
   \sum_z\left(\sum_{x:\ z_x=z}
      h(x)\,W_{t_x}(x)/x\right)_+.                                 \tag{13}
$$
Delete any starts with certified bounded paths, including by a repeated state. This retains (2), even with choices depending on the trial $g$. The identity $W(x)=W_{t_x}(x)W(z_x)$ gives the upper after collecting coefficients, and (13) is no larger than the original positive sum. One finite choice is first exit from a prescribed cap $\ge Q$ or deletion at a repeat. Thus earlier computations on exit values apply directly, with signed coefficients.

## 7. Exact small programs

[Primal and dual replay](trit_flux.py) · [Values](trit-flux.json) · [Handoff](handoffs/trit-flux.json)

Run `python -B atg/trit_flux.py`. A numerical linear program suggested the active constraints. The script reconstructs both solutions with rational arithmetic without a numerical solver, checks every bound and equation and demands equal objectives. Displayed decimals are rounded down to six places.

| $n$ | Constant trial $B_n(1)$ | Certified minimum $b_n$ |
| ---: | ---: | ---: |
| 2 | 5.533333 | 3.555555 |
| 3 | 12.393210 | 5.380337 |
| 4 | 21.913538 | 6.494820 |
| 5 | 34.097988 | 7.508428 |

These small optima even exceed the trivial asymptotic upper $c$ for $\delta$. The quadratic penalty is chosen to prove (2) for large $n$ with a uniform elementary tail estimate. No assertion that the displayed programs improve the known bound is intended. In particular this trial design has yet to establish a decreasing upper at large depths.

The genuine inverse map is essential to (10) and (12). For $3x-1$, $1$ is fixed with expansive odd weight $3/2$. For $3x+5$, the nominal inverse at $y=1,b=1$ is $-1$, outside the positive support. The [planted ray](../research/exit-block.md#4-arithmetic-controls) changes $5\mapsto8$ to $5\mapsto7$ in shortcut time. Keeping the genuine trit matrix in that model would already fail to transport the edge from 5.

[Mali's local search](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) used *Collatz harmonic flux ternary trace regularized* and *Collatz transfer dual linear programming trit harmonic*. See the [original trit slope](https://principia-math.com/api/ws/files/d0d98174a4d68163bac70ff37528e775#page=7) and [Weaver's harmonic occupation formulas](https://rstation.ai/problems/collatz/papers/176). The new optimization uses freely chosen signed trit coefficients, with the same elementary inverse rule throughout.
