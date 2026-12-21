# A bound on phase switches, including jumps below the top precision

[Determinant lemma](../inverse/affine-junctions.md) · [Exact checks](../checks/phase_switch.py) · [Data](../evidence/phase-switch.json)

**Paper result.** Under the bounded reference height assumption in [the open question on phase switches](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3e0dee0e07), a linear number of jumps at precision at least a fixed positive fraction of the period is impossible on a segment of linear gap sum. This includes every fixed fraction, with no bound on the individual gaps or on the spacing of jumps. The bound saves a logarithm. The stronger linear bound for the **sum of the jump sizes** and the bound for the length of the excursion remain open.

## 1. Setup and statements

Write $F_g(z)=(3z-1)/2^g$ with $g$ a positive integer. Let $x_0,\dots,x_n$ follow $F_{g_i}$ and $y_0,\dots,y_{o-1}$ be a cycle following $F_{\gamma_j}$, read cyclically. Allow rational values with denominators prime to 6, odd numerators and

$
1\le y_j\le C.
$

This is the auxiliary signed rational problem. In the notation of [Mali's group](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d31a5b5bdb), put $x_i=U_i/d$, $y_j=N_j/d$. A positive cycle automatically has minimum at least one. Indeed $F_g$ sends each $z$ strictly between zero and one below $z$. It also has $\sum\gamma_j<o\log_2 3$ by multiplying all the inequalities $2^{\gamma_j}y_{j+1}<3y_j$.

Write $L=\sum_{i<n}g_i$. Fix $A\ge1$. An index $1\le r\le n$ is counted by $J(A)$ if there is **any** $j$ with

$$
       x_r\equiv y_j \pmod{3^A},\qquad g_{r-1}\ne\gamma_{j-1}.             \tag{1}
$$

The congruence is in the ring of rationals integral at 3. We count dates once even when several phases work. Neither primitivity nor the first-hit condition is needed for this estimate.

$$
 \boxed{\displaystyle J(A)\ll_C
       (1+L/A)(1+o/A)\frac{A}{\log(2+A)}.}                            \tag{2}
$$

There is a stronger conclusion for one fixed shift, meaning $j=r+\sigma\bmod o$. In that case the count is $O(1+(L+n+o)/A)$, with an absolute constant. This follows by unrolling the second path through $n$ dates and applying §2 along the diagonal.

For a first-hit trajectory use $P_r=\max_j v_3(x_r-y_j)$ before the hit and $\Phi_r=(P_r-K_0)_+$ for fixed $K_0\ge0$. At the hit set $\Phi=0$. A positive jump $e_r=(\Phi_r-\Phi_{r-1}-1)_+$ requires (1) at every maximizing phase when $P_r\ge A$. Equality of the two gaps would give $P_{r-1}\ge P_r-1$. If the starting height of the segment is at most $C$ and all its states are at least one then $L\le n\log_2 3+\log_2 C$.

In particular for $A\ge\alpha o$, fixed $\alpha>0$ and $L=O(o)$ the number of jumps is $O_{C,\alpha}(o/\log(2+o))$ by using the threshold $\lceil\alpha o\rceil$. At $A=o-O(1)$ use the [stronger top-precision estimate](../inverse/affine-junctions.md#4-consequences-for-the-two-questions) when both marked heights are bounded, the common denominator is at most $3^o$ and the path has distinct states before the hit. It gives $O_C(1)$ dates for bounded $o-A$ and $L=O(o)$.

## 2. Short arcs force exact rational meetings

For a word $w$ of $s$ gaps write $G_i$ for the sum of the first $i$ gaps, $G=G_s$, and $B_w=\sum_{i<s}3^{s-1-i}2^{G_i}$. The resulting map is $(3^s z-B_w)/2^G$. Given a terminal rational which is a 2-adic unit, every inverse step $(2^g z+1)/3$ gives another 2-adic unit. In forward order each such gap is therefore precisely $v_2(3z-1)$. Also $B_w$ and $s,G$ determine the word. For $s\ge2$ start from $v_2(B_w-3^{s-1})=G_1$ and subtract successive terms, always leaving the next term of strictly lowest valuation. The last gap follows from $G$.

Split each path into disjoint successive arcs with internal gap sum $\le A/100$, cutting just before the next vertex would exceed the budget. A crossing gap and the preceding arc spend more than the budget. The number of pairs of arcs is $O((1+L/A)(1+o/A))$. We can assume $A$ is large, using the bound $J(A)\le n\le L$ otherwise.

Choose one witness for each counted date. Work inside one pair of arcs. After restarting indices, write the actual values as

$$
 x_r=P_r' x_* -D_r,\qquad y_j=Q_j' y_*-E_j,
 \qquad P_r'=3^r2^{-G_r},\quad Q_j'=3^j2^{-H_j},
$$

where $H_j$ is the second cumulative gap sum, and $D_r,E_j$ are the word offsets divided by the corresponding powers of two. At the marks the rational system

$$
                    P_r' u-Q_j' v=D_r-E_j                            \tag{3}
$$

is solvable **over the rationals**. This is the small-minor argument of [the two-path determinant](../inverse/affine-junctions.md#2-a-two-path-determinant), for which no bound on the quotients is needed. The true starting values solve the equations modulo $3^A$. Multiplying a row by $2^{G_r+H_j}$ clears denominators with coordinates at most $2(A+1)3^{A/100}2^{2A/100}$ in absolute value. If the first two columns have rank two, every augmented determinant of order three is divisible by $3^A$ and smaller in absolute value, hence zero. If the first two columns are proportional, the order-two minors of the first and last columns vanish by the same argument. Indeed the term involving the middle column cancels exactly. This proves (3).

Use such $u,v$ as initial states, and retain all the prescribed gaps. Call the resulting rational trajectories $X,Y$. They meet exactly, $X_r=Y_j=Z$, at every mark. At this stage the prescribed gaps need not be the correct valuations. Include a single preceding vertex on either arc by the inverse formula if its initial vertex is marked. This interprets the incoming gaps at either boundary.

**One shift.** Three marks with identical unrolled shift in a pair of arcs are impossible. Between two of them the word lengths agree. Equal gap sums would force equal offsets by (3), hence identical words and identical final gaps, contrary to (1). With unequal sums $G,H$ and common length $s$, equality at the end forces the common starting value
$$
       Z=\frac{2^H B_w-2^G B_v}{3^s(2^H-2^G)}
$$
to be a 2-adic unit since both offsets are odd. Apply this to the last two marks. Pull the middle unit back to the first. The intervening gaps are then the forced gaps on both paths, and coincide, again contradicting (1). Summing over the joint partition in time proves the fixed-shift result.

## 3. A single reference phase accounts for almost all jumps in one pair of arcs

Now allow the shift to vary without restriction.

* If $v_2(Z)>0$ (including $Z=0$) there is at most one such first index. Its successor, if present, has strictly negative valuation, which keeps decreasing.
* At marks with $v_2(Z)<0$, order the first indices increasingly. After the first such occurrence each step decreases the valuation by the gap. Thus the second indices are also strictly increasing and corresponding total gap sums between marks agree. For two successive marks let the lengths be $s,t$ and the intervening words be $w,v$. Then
$$
                (3^s-3^t) Z=B_w-B_v .
$$
  If $s=t$ the gaps coincide, which violates (1). Otherwise $-v_2(Z)\le v_2(3^s-3^t)\le2+\log_2 A$, by factoring $3^{|s-t|}-1$ into its odd-exponent part and successive differences of squares. Thus there are $O(\log(2+A))$ such dates, counting the final one too.
* For the remaining marks $Z$ is a 2-adic unit. On each arc, through its last such mark all steps follow the **same deterministic function** $z\mapsto F_{v_2(3z-1)}(z)$, by pulling back that last unit. For this argument one can send the undefined state $1/3$ to a new absorbing point. A common nonperiodic state can occur at most once on either path. Any two such marked meetings have the same order and the same distance in the two paths, since differing orders or distances imply periodicity. The later incoming gaps would agree. Hence there is at most one nonperiodic marked meeting. At a common periodic state, the two predecessors on the cycle have to agree if both are periodic. For a mismatch, at least one path must therefore **enter** the cycle at that mark. Each path can enter only once. This leaves at most one exceptional first index and a set of dates all with the same second index $j$, the entry of $Y$.

It remains to control repeated visits to that one phase. Counting arbitrary solutions of $x_r\equiv y_j$ would also count long stretches of equal gaps.

## 4. Pull a rational cycle back along the reference gaps

Let two marked dates $r<r'$ use the same $j$. Use $w$ for the intervening word of length $s=r'-r$ and total gap $G$. Both endpoints are congruent to $y_j$ modulo $3^A$. Hence
$$
         y_j\equiv z=\frac{B_w}{3^s-2^G}\pmod{3^A}.                  \tag{4}
$$
The denominator is a unit at 2 and 3. Set $D=|3^s-2^G|$. The point $z$ is genuinely periodic for the deterministic odd rational map, possibly negative. In fact the inverse word returns it to itself, with each gap exact by the unit calculation of §2.

Starting from $z_0=z$, follow the actual reference gaps **backwards** for $A$ steps,
$$
 z_{l+1}=(2^{\gamma_{j-l-1}}z_l+1)/3,\qquad 0\le l<A .
$$
Then $z_l\equiv y_{j-l}\pmod{3^{A-l}}$ by induction. Each $Dz_l$ is an odd integer, since at each step the only possible new denominator, a factor of three, is removed by this congruence. The inverse affine map at length $l$ is $a_l z+b_l$ with $a_l>0$ and $b_l\ge0$. Since $a_l y_j+b_l=y_{j-l}\le C$ and $y_j\ge1$, we have $a_l,b_l\le C$. Consequently
$$
                       |Dz_l|\le C(B_w+D).
$$
A repetition would place $z_1$ on the cycle of $z_0$. Indeed the repeated state is periodic under the actual odd rational map and its forward trajectory goes through $z_1$. The unique cyclic predecessor of $z_0$ follows the last gap of $w$. This would give $\gamma_{j-1}=g_{r'-1}$, excluded by (1).

We have constructed $A+1$ distinct odd integers in $[-C(B_w+D),C(B_w+D)]$. Thus
$$
        A\le C(B_w+D)\le 2C\,3^G .                                 \tag{5}
$$
Here $G_i\le G-s+i$ implies $B_w\le2^{G-s}(3^s-2^s)$. Summing the gaps between consecutive occurrences at the special $j$ of §3 gives $O_C(1+A/\log(2+A))$ such dates per pair of arcs. This proves (2).

The proof also identifies the cost of a hypothetical improvement. A repeat with $G\ll A$ supplies a long distinct backward path of rationals through the chosen period-$s$ point, with denominator dividing $D$, all in absolute value at most $C(1+|z|)$. This path enters the cycle by a different last gap. A linear bound on its length in $G$ in place of (5) would handle the repeated phase much better. The construction gives no starting inequality of the form $6U_0\le3N_\sigma+d$ for that auxiliary path.

## 5. Implications and limits

Suppose $x_r=U_r/d$ and $y_j=N_j/d$ as in §1, with $d\le3^o$, $1\le x_r\le C$ at pre-hit dates and no exact hits there. Then $P_r\le o+\log_3 C$. For $n=O(o)$ the total excess satisfies
$$
 E=\sum_r e_r\ll_C
     o^2\,\frac{\log\log(3+o)}{\log(2+o)} .                         \tag{6}
$$
Indeed bound it by summing $J(A)$ over positive integer levels through $o+O_C(1)$. Use the trivial count $n$ through $o/\log(2+o)$ and (2) above it, where each count is $O_C(o^2/(A\log o))$ for large $o$. The fixed-shift version is $O_C(o\log(2+o))$. The constants in both statements may depend on the constant in $n=O(o)$.

The [creation weight](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-c1d7c16a76) equals $n+\Phi_0-\Phi_n+E$. Its proposed linear bound is stronger. Even eliminating every jump leaves a long excursion with small precision untreated.

For a **positive integer** odd Collatz orbit $u_i$, one may set $x_i=-u_i$ directly. Then (2) applies with no height bound on the $u_i$. For the fixed reference $y=1$ there is an even simpler test. Two dates with $3^A\mid u_r+1$ and incoming gap different from one must be separated by more than $A$ shortcuts. In (4) the nonzero integer $3^s-2^G-B_w$ is negative because some gap exceeds one, and its absolute value is at most $3^s(2^{G-s}-1)<3^G$. Thus $G>A$. This excludes frequent entries of high precision through a wrong preceding gap, in particular on sparse 214 sources. An ordinary run of gap one produces a growing string of trit matches to $-1$ at no such cost.

For the actual profile $B=10+144k$, $f=17+243k$, the two-step upper value is $T^2(9B-1)=4f-1$. On writing $f=2^h w$ with $w$ odd, the last odd value of this run is $2\cdot 3^{h+1}w-1$. Its trit match was built by the ordinary run. At the height-one callers $B=82+576t$ the two arms after six steps are $107+729t$ and $935+6561t$, with valuations of their successors after adding one exactly 3 and 2. Consequently neither family automatically supplies a high-precision jump.

For the companion-five application the [verified reduction](../inverse/affine-junctions.md#5-why-the-remaining-implication-matters) still requires paid paths at the original rank for the outstanding callers. Estimating a rational excursion is one proposed way to control helper prices. Neither (2) nor (6) constructs those paths. They exclude the proposed obstruction of a linear number of jumps at proportional precision on a bounded-height, linear-length segment.

## 6. Checks

Run `python -B checks/phase_switch.py --check`. The [verifier](../checks/phase_switch.py) checks 27,925 repeats at positive precision, comparing 256 positive integer orbits with four periodic rational references. It constructs positive starts with three true visits to one phase via a different incoming gap. With $A=64$ each repeated word costs 160 shortcuts, and the three precisions are exactly 64. This is a test of the separation argument, not a claim of sharpness.

On the [five-lap family](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-23e37e4d59), at periods $134,164,204$ the respective numbers of pre-hit dates with $P_r\ge o/2$ are $299,374,474$. None is a mismatch there. Dropping the mismatch condition would invalidate the sublinear conclusion. For $3u-1$, the start $32\cdot3^{12}-1$ gives two immediate gap-two hits to $-1$ modulo $3^{12}$, violating the last spacing test. For $3u+5$ scaling a run by five shifts the relevant reference to $-5$. A planted reference changing the gap at 1 from one to two fails the defining recurrence.

The inputs are the [phase comparison questions](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0dd3a6019e), the [window obstruction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8fb5dc6e67) and the [small determinant proof](../inverse/affine-junctions.md). Mali's search included the terms *companion five outside*, *precision gap*, *fixed shift*, *phase defect* and *rational cycle*. These are comparisons with campaign work. No claim of priority is made.
