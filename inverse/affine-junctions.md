# A determinant bound for affine repeats in a contracting pivot

**Paper theorem.** The general start-set problem in [Mali's bounded-gap reduction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d31a5b5bdb) admits an $O(o-A+1)$ bound. On an actual first-hit segment a direct comparison of the two paths removes both separation and edge-word restrictions. With compact marked heights the visits at precision $o-O(1)$ contribute $O(o+t)$ to the forward excess over $t$ steps. This answers the top-precision question of [n-3e0dee0e07](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3e0dee0e07). The lower levels, the length of the excursion and the actual descent callbacks require more.

[Exact tests](affine_junctions.py) · [Certificates](affine_junctions.json) · [Report](handoffs/affine-junctions.json)

## 1. Which trajectories are involved?

For an odd positive $d$ prime to 3 consider the odd-to-odd recurrence

$$
 2^{g_i} X_{i+1}=3X_i-d,\qquad g_i\in\mathbb Z_{>0}. \tag{1}
$$

All states below are odd integers. Dividing by $d$ and changing sign gives the ordinary odd Collatz map on **signed rationals**. The descent application studies an auxiliary rational pivot with an eventually periodic parity word. No general periodicity assertion for rational or integral inputs is used.

For a positive cycle $N_i$ of (displayed) length $o$ write its gaps as $\gamma_i$ and $L=\sum_{i<o}\gamma_i$. We take $d$ to be the reduced common denominator. For a word $w$ of length $s$, put $G_j=\sum_{\ell<j}w_\ell$, $G=G_s$ and

$$
 B_w=\sum_{j<s}3^{s-1-j}2^{G_j},\qquad
 F_w(z)=(3^sz-B_wd)/2^G. \tag{2}
$$

Then $(3^o-2^L)N_i=d B_{\gamma[i,i+o)}$. In particular $L<o\log_2 3$, $d\mid(3^o-2^L)$, and $d<3^o$. Each $N_i$ is prime to 3 by (1).

Use an actual path $U$ of (1) up to its first aligned hit $U_T=N_{\sigma+T}$ for a fixed phase offset $\sigma$. Before $T$ it has no equality with **any** cycle phase. An earlier equality would force the entire future to follow that cycle, and equality with the designated phase at $T$ forces equality at the earlier index by periodicity. A repeated $U_j$ before $T$ is likewise impossible, since a repeated state would already lie on the same cycle. These conclusions also hold when the displayed cycle repeats a shorter period.

Two problems arise in the [quotient graph](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0dd3a6019e).

* **Possible edges.** Bound the number of phases $i$ for which, for some $j\not\equiv i+s\bmod o$ and some $w$ in a fixed finite list,
$$
  3^s N_i-2^G N_j-B_wd\equiv0\pmod{3^A}. \tag{3}
$$
  This is exactly the encoding test. The past-window encoding at phase $i$ equals $-N_i/d\bmod 3^A$ by (2) on the last $A$ steps. Substituting into equation (1) of [n-d31a5b5bdb](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d31a5b5bdb) and clearing units gives (3). The divided form retains the low-$s$ congruence of that note.
* **Actual visits.** Count dates $r<T$ with $U_r\equiv N_i\bmod 3^A$ for some $i$. Two such dates separated by $s$ imply (3) with their connecting word, before deciding whether the phase changed. Counting dates directly avoids any restriction on that word.

## 2. A two-path determinant

Take two finite paths $X,Y$ of (1) of total gap sums $L_X,L_Y$. Assume the states of $X$ are pairwise distinct. Fix integers $a,b\ne0,c$ and $K\ge1$. For any integer $A\ge1$ mark pairs with

$$
  aX_r+bY_t+cd=k_{rt}\,3^A,\qquad k_{rt}\in\mathbb Z,\quad 1\le |k_{rt}|\le K. \tag{4}
$$

**Claim.** The number of distinct first indices of marked pairs is at most

$$
 O_{a,b,c}\!\left((1+L_X/A)(1+L_Y/A)(1+\log K)\right). \tag{5}
$$

The construction follows the forced-divisibility versus real-size argument in [ATG, Theorem 2.1 and proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518). We use a small matrix of local affine coefficients. The quotient of each row is controlled separately at 2 and 3 **after** proving a simultaneous rational rank drop. The proof needs only elementary determinant arithmetic.

Partition each path into arcs of internal gap sum at most $A/100$ by cutting before each next vertex that would violate the budget. The gap across a cut, together with the preceding arc, costs more than $A/100$. There are at most $1+100L_X/A$ arcs on the first path and likewise on the second. Work on one pair of arcs with indices restarted at zero, writing

$$
 X_r=P_r X_0-D_rd,\quad P_r=3^r2^{-G_r},\qquad
 Y_t=Q_tY_0-E_td,\quad Q_t=3^t2^{-H_t}.
$$

Here $G_r,H_t$ are the local cumulative gap sums, $D_r,E_t$ the corresponding offsets $B/2^{\text{gap sum}}$. Form one row per marked pair

$$
 [P_r,Q_t,C_{rt}],\qquad C_{rt}=c-aD_r-bE_t.
$$

The third column is in the span of the first two modulo $3^A$, since $d$ is a unit there and

$$
  aX_0P_r+bY_0Q_t+dC_{rt}=3^A k_{rt}. \tag{6}
$$

Multiply each row by $2^{G_r+H_t}$. Its coordinates become integers of absolute value at most

$$
 M=(1+|a|+|b|+|c|)(1+A)\,3^{A/100}2^{2A/100}.
$$

Every order-three determinant is divisible by $3^A$ and at most $6M^3<3^A$ in absolute value for large $A$. Thus all vanish. If $P,Q$ are proportional over $\mathbb Q$, each order-two minor of $[P,C]$ also vanishes. Indeed eliminate the first two terms of (6) between two rows by cross-multiplying with $P$. The exact proportionality kills the $Q$ term regardless of its proportionality denominator. After clearing powers of two the remaining minor is divisible by $3^A$ and has size at most $2M^2<3^A$. Therefore, whenever there are marks,

$$
 C\in\operatorname{span}_{\mathbb Q}(P,Q),\qquad
 k_{rt}=\alpha P_r+\beta Q_t\quad\text{with fixed }\alpha,\beta\in\mathbb Q. \tag{7}
$$

This rank argument imposes **no height bound** on the quotients and even permits zero quotients. It also gives rational initial values for which all the marked affine relations are exact. The excluded bounded range of $A$ in (5) is covered by counting all $X$ indices.

## 3. Counting the surviving starts

Put $D=\lceil\log_2(2K)\rceil$. For nonzero $\alpha$ the valuations of $\alpha P_r$ at 2 and 3 are respectively $v_2(\alpha)-G_r$ and $v_3(\alpha)+r$. One strictly decreases and the other strictly increases. The same holds for nonzero $\beta Q_t$ as $t$ increases. Each nonzero integer quotient in (4) has both valuations in $[0,D]$.

If $\beta=0$, at most $D+1$ first indices occur by the valuation at 3. If $\alpha=0$, at most $D+1$ second indices occur. Each then gives only one $k$ and hence only one $X_r$ by (4), so at most one $r$.

For nonzero $\alpha,\beta$, set aside the at most $2(D+1)$ first indices for which at least one valuation of $\alpha P_r$ lies in $[0,D]$. Four cases remain.

* If both valuations are negative, both must equal the corresponding valuations of $\beta Q_t$. Thus $t-r$ and $H_t-G_r$ are fixed. It follows that $Q_t/P_r$ is constant, $k$ is a fixed nonzero multiple of $P_r$ and at most $D+1$ first indices occur.
* If exactly one valuation is negative, it must match the other term's valuation at that place. The other term must have its second valuation in $[0,D]$, since $\alpha P_r$ has that valuation larger than $D$. There are at most $D+1$ choices of $t$ and the matching valuation fixes $r$. This covers two cases.
* If both valuations exceed $D$, at most $D+1$ choices of $t$ are possible. Two different first indices with the same $t$ would give different integers $k$ whose difference has absolute value at most $2K$ and valuation at 2 larger than $D$, impossible.

The total is at most $6(D+1)$ per pair of arcs. This proves (5).

## 4. Consequences for the two questions

**Start set.** Assume a primitive cycle, $1\le A\le o$ and require $N_i,N_j\le Cd$ at the endpoints in (3). Then the number of start phases is

$$
 \boxed{\ O_{C,\mathrm{list}}(1+o-A)\ }. \tag{8}
$$

There is no restriction on the cycle alphabet. For the denominator-comparable version $d\ge c_0 3^o$ of the problem, primitivity follows for large $o$. A shorter period would have length $p\le o/2$ and $d<3^p$. The finitely many remaining lengths can be absorbed with a constant depending on $c_0$.

To apply (5) to two copies of one period, first rule out a zero quotient in (3). If $F_w(N_i)=N_j$, reconstruct every intermediate value backwards by $z\mapsto(2^g z+d)/3$. Starting from odd $N_j$, every reconstructed value is a 2-adic unit rational. Thus each assigned $g$ is the exact forward valuation, so from $N_i$ the word follows the actual cycle for all $s$ steps. Distinct phases of the primitive cycle have distinct states by determinism. Hence $j\equiv i+s$, excluded. Now take $(a,b,c)=(3^s,-2^G,-B_w)$ and $K=\max(1,[(3^s+2^G)C+B_w]\,d/3^A)$. For $A\ge o/2$, (5) gives (8) since $L=O(o)$ and $\log K=O_{C,w}(1+o-A)$. For $A<o/2$ count all $o$ phases. Sum over the list.

**Actual visits.** In any interval of $n$ consecutive pre-hit dates count dates with

$$
 U_r,N_i\le Cd,\qquad U_r\equiv N_i\pmod{3^A}
 \quad\text{for some }i. \tag{9}
$$

They number at most

$$
 \boxed{\ O_C\!\left((1+n/A)(1+o/A)
                    (1+(\log_3d-A)_+)\right)\ }. \tag{10}
$$

The interval can contain states outside the height bound. Indeed restrict $X=U$ from the first marked date to the last. Each pre-hit state is $>d/3$ by positivity of the next one, and the upper endpoint estimate in (1) gives total gap sum $\le n\log_2 3+\log_2(3C)$. Take $Y$ to be one period of $N$, and $(a,b,c)=(1,-1,0)$. The pre-hit property provides distinct $X$ states and excludes zero quotients. Equation (5) with $K=\max(1,Cd/3^A)$ proves (10). In particular for all $A\ge1$ the count is

$$
 O_C\!\left((1+n/o)(1+(o-A)_+)\right), \tag{11}
$$

using the trivial bound $n$ at $A<o/2$. This includes visits built by gradual ramps. It counts the dates themselves even if the orbit changes the comparison phase many times.

**Jump budget.** Use $P_r=\max_i v_3(U_r-N_i)$, $\Phi_r=(P_r-K_0)_+$ before the hit and $\Phi_T=0$, for any fixed $K_0\ge0$ as in [the creation-weight identity](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-c1d7c16a76). A jump of size $e_r=(\Phi_r-\Phi_{r-1}-1)_+$ satisfies $e_r\le P_r$. If $P_r\ge o-h$ for fixed $h\ge0$ and a maximizing phase meets the two height bounds in (9), then $P_r\le o+\log_3 C$. The total of these $e_r$ over $n$ dates is therefore $O_{C,h}(o+n)$ by (11). The same conclusion holds for $P_r\ge\log_3 d-h$ when $\log_3 d\ge\theta o$ with fixed $\theta>0$, by (10), with a constant also depending on $\theta$.

## 5. Why the remaining implication matters

For the [excursion problem](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b87e17efdf) the start condition is $6U_0\le3N_\sigma+d$. The proofs above do not use it. On a segment of $t$ steps the exact identity is

$$
 W=\sum_{r=1}^t(\Phi_{r-1}-\Phi_r+1)_+
   =t+\Phi_0-\Phi_t+\sum_{r=1}^t e_r.
$$

The top fixed-width band is now paid when both marked heights are bounded multiples of $d$ and $t=O(o)$. To deduce $W=O(o)$ in the compact regime still requires a linear bound on the other jumps **and** on $t$. A long interval with low precision would evade the determinant argument. For general pivots one also needs control of large normalized heights. A linear bound on the entire first-hit length would bound the number of medium resets, since each consumes at least one step. It would still take a separate price calculation and a construction of acceptable helpers or stock payments to discharge the actual Kept obligation. This argument alone supplies neither a paid witness nor a proof of either official open step.

A concrete verified interface is [Row314BinaryOutside.open_steps_iff_outside](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FRow314BinaryClosure.lean&raw=1), file lines 395–433 at the 20 December 2026 ledger snapshot. For a rank parameter $R>2^{77}$ it suffices to prove the joint-rank goal at every explicit source which is unpaid, off-chart and has unswapped parent. Such a proof implies both noDivergentOrbit and noNontrivialCycle by that equivalence. The contracting rational pivot in (1) is an auxiliary object in a proposed way of estimating allowable helper prices for some of these sources. It does not represent every source. See [the pivot examples](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-f9670e7878) for the distinct expanding regime.

## 6. Falsification tests and prior art

Run `python -B inverse/affine_junctions.py` from the repository root. The exact lookup table checks all words of lengths 2 to 4 with gaps 1 to 5, endpoint cap $400d$, at $A=o-h$.

| Displayed cycle | Starts at $h=5,10,20$ | Starts with zero quotient |
|---|---:|---:|
| $(3,2,6,1)(2,1)^{80}$ | 9, 14, 24 | 0, 0, 0 |
| $(1,1,1,3)(2,1)^{80}$ | 9, 14, 24 | 0, 0, 0 |
| $(1,1,2)^{40}$ | 120, 120, 120 | 120, 120, 120 |

The third row is the obstruction to (8) without primitivity. On the actual [five-lap family](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-23e37e4d59), at $k=65,80,100$, (9) has 7, 20, 64 dates respectively for the three $h$ values in every run. None has a mismatch at the preceding gap. At $A=o/2$ the counts are 299, 374, 474 as $k$ increases. Thus bounded counts at proportional precision need a genuine jump test. These finite data are controls for the argument, with no inference of uniform constants from the sample.

Two conventions help reconcile [n-8fb5dc6e67](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8fb5dc6e67) and [its audit](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-feb8bbd55c). For the two seven-gap words there, the common $B_w$ residue is 217 and the normalized encoding $2^{-11}B_w$ is 911 modulo $3^7$. Also $3^o-2^L\ge c_0 3^o$ gives $L/o\le\log_2 3+o^{-1}\log_2(1-c_0)$, so this comparison alone supplies no fixed gap below $\log_2 3$. A bound $N_i\le Cd$ at **all** phases separately gives $L/o\le\log_2(3-1/C)$ by multiplying (1). Neither strengthened estimate is needed here.

Mali's public literature index was queried with *Collatz rational cycles affine overlap 2-adic 3-adic valuation determinant congruence*. It pointed to [Lagarias, Acta Arithmetica 56 (1990), 33–53](https://doi.org/10.4064/aa-56-1-33-53) for rational cycles. The search used the abstract and citation index and gave incomplete coverage. The general strategy of forcing small minors to vanish by congruences predates ATG, for example in the [arithmetic determinant method](https://doi.org/10.1112/plms.12508). The application here uses a single fixed modulus on two short pieces, followed by the elementary two-valuation count in §3.
