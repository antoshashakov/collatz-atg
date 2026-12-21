# A growing interval removed from the actual signed sum

**Boundedness only.** A family of positive progressions can be lifted from the *negative* shortcut dynamics for many consecutive dates. This gives a vanishing upper for the entire initial interval of a signed flux, extending above the input period by a growing factor. A [separate progression estimate](odd-ap.md) identifies the flux with the one needed for the finite-cap problem. The signed sum on the remaining larger arguments is open.

[Exact replay](checks/negative_lifts.py) · [Data](evidence/negative_lifts.json) · [Handoff](handoffs/negative-lifts.json)

## 1. Finite test

Let $X=2^k$, $N=X/32$, $L\ge3X$, and use the [first-exit weight](../atg/finite-flux.md#1-statement) $W_L$ of the shortcut map $T(2x)=x,\ T(2x+1)=3x+2$. Use the actual late fraction
$$
 \Lambda_{k,L}=\Pr\{k<\tau_L(i+j)<\infty\},\qquad
 X\le i<2X,\quad 0\le j<N.
$$
Choose $D\ge3$ odd with $d=2^D-1\le k^{9/10}$. In particular $3\nmid d$. Write
$$
 M_D=D(D+1)/2,\quad g(x)=d\mathbf1_{x\equiv-1\bmod d},\qquad
 h=\frac1{M_D}\sum_{j=1}^D (B^j g-g),
 \tag{1}
$$
where $Bf(y)=\frac12 f(2y)+\frac32\mathbf1_{y\equiv2\bmod3} f((2y-1)/3)$. The input period is $d$, and a common output period is $3^D d$. In (1) the dates are divided by **their sum**. This compensates for the $j$ steps in each summand.

Set $U=(\ln X)/4,\ V=(\ln X)/2$, and
$$
 R(y)=\frac1{V-U}\int_U^V\mathbf1_{y<e^s}\,ds.
$$
Thus $R$ equals one up to $X^{1/4}$ and zero from $X^{1/2}$ onward. For $1\le H\le D$ put
$$
           {\cal E}_{k,L}(D,H)=
              \sum_{y\ge Hd} R(y)h(y)\frac{W_L(y)}y .
$$
We obtain
$$
 \boxed{\quad
 \Lambda_{k,L}\ \le\ C{\cal E}_{k,L}(D,H)
       +O\left(\frac{H}{D}+\sqrt{\frac{d\log^5(2d)}k}\right)
 \quad} \tag{2}
$$
with $C>0$ absolute. In fact the **positive part** of the entire removed sum is $O(H/D)$ without using a single value of the label. Section 4 allows $H=D^{1.074}$ with an $o(1)$ error under the stated mixed-moment input. The construction works unconditionally on the behavior of *negative* trajectories.

In particular use $D\to\infty$ through odd integers, $k=\lceil d^{6/5}\rceil$, $H=\lfloor\sqrt D\rfloor$, and $L=3X$. It suffices to prove
$$
 \liminf_{D\to\infty}{\cal E}_{k,L}(D,H)\le0 . \tag{3}
$$
Indeed (2) gives an unbounded subsequence of $k$ with $\Lambda_{k,L}\to0$. The [late criterion](../research/late.md) gives the official boundedness step. This fraction is the squared late error divided by $XN$. For the integral approximation of rank at most $N/16$, add the proved vanishing prefix error, with zero denominator and divisibility losses. No comparison excluding a nontrivial cycle is involved.

## 2. The negative arithmetic

For $x=md-1$, $m\ge1$, put $b_0=m+1$, $b_{j+1}=-T(-b_j)$. Thus $b_j$ follows the positive shortcut with odd rule $(3b-1)/2$. Write $p_j$ for its odd count through $j$ departures and
$$
 A_j=3^{p_j}2^{-j},\qquad
 V_j=\prod_{\substack{i<j\\ b_i\ {\rm odd}}}\frac{3b_i}{3b_i-1}.
$$
Because $x+b_0=m2^D$, the low $D$ bits agree with those of $-b_0$. Therefore for $0\le j\le D$,
$$
        T^j x=m2^{D-j}3^{p_j}-b_j,\qquad
        A_j=b_j V_j/(m+1),\qquad
        T^j x\ge A_j x. \tag{4}
$$
The last inequality uses the nonnegative offset on the positive input. In particular $T^j x\ge(d-1)/2$ for the whole range, and $T^j x< Hd$ implies $b_jV_j<3H$. It also implies $m\le H2^j+1$ directly by halving.

There is an exact summability bound **even on cycles** of the negative dynamics,
$$
                 \sum_{j\ge0}(b_j V_j)^{-1}\le6.                \tag{5}
$$
At an odd departure, $V_j^{-1}-V_{j+1}^{-1}=1/(3b_j V_j)$. The intervening even entries preceding each odd entry cost at most that odd entry in the sum by geometric halving. This proves (5) with no restriction on the length of the path.

For positive arguments, $(B^j g)(y)$ sums $d A_j$ over the actual positive preimages $x=md-1$ with $T^j x=y$. That is because both inverse branches, whenever legal, are positive. By (4), $dA_j/y\le d/x\le 2/m$. By (5), a given $m$ can be charged at most $18H$ times. Consequently
$$
 \sum_{1\le y<Hd}\frac{h(y)_+}{y}
     \le\frac{36H}{M_D}\sum_{1\le m\le H2^D+1}\frac1m
     \ll H/D .                                                   \tag{6}
$$
The negative term removed from (1) has total absolute cost $O((1+\log H)/D)$ here. The bound (6) thus controls either sign before looking at the future of any positive input.

The same elementary proof works with $d$ replaced by an odd $q\ge7$ congruent to $-c\bmod 2^D$ for any fixed positive $c$. Use $b_0=cm+1$ in (4), replace $m2^D$ by $m(q+c)$ in the first identity, and allow constants to depend on $c$. For instance $3^n\equiv-5\bmod2^D$ is possible since 3 generates all units congruent to 1 or 3 modulo 8 in this ring. This follows from the order $2^{D-2}$, obtained by successive squaring starting at $3^2=9$. The choice $d=2^D-1$ makes the useful date proportional to the bit length of the modulus.

## 3. Upper with the actual finite labels

Use $\mathcal H,\mathcal O$ on $I=[e^U,e^V)$ as in [the progression estimate](odd-ap.md#1-the-estimate). Write $\mu=\mathcal H(1)$. The [finite trit upper](../atg/finite-flux.md#1-statement) at constant input, together with its (4) and (6), gives
$$
            \Lambda_{k,L}\le C_0\mu+O(1/k).                    \tag{7}
$$
In detail, average the boundary $F(v)-\mathbb E F(v+Z)$ there over $k/4\le v\le k/2$. For each shift $Z=-1$ or $\log_2(3)-1$, integration cancels the interior and leaves $-Z\ln(2)\mu+O(1/k)$, since the increments of $F$ over bounded intervals are bounded. Thus the averaged boundary is $c\mu+O(1/k)$, where $c=\ln2-(\ln3)/2>0$.

Consider now
$$
        J_j=\sum_{y>0} R(y)(B^j g-g)(y)W_L(y)/y .
$$
For $j\le D$ we have the **exact** identity
$$
 J_j=\sum_{x>0}g(x)\frac{W_L(x)}x\big[R(T^j x)-R(x)\big].       \tag{8}
$$
Any nonzero cutoff at either endpoint forces $x<2^j e^V$. All intermediate values are then below $L$ for large $k$ by $T^i x+1\le(3/2)^i(x+1)$ and $D=O(\log k)$. Therefore $W_L(x)/x=(3^{p_j(x)}/2^j)W_L(T^j x)/T^j x$ with the actual odd count $p_j(x)$.

Except on log intervals of length $O(j)$ about the endpoints of $I$, the bracket in (8) equals $\mathbf1_{x\in I}\ln(x/T^j x)/(V-U)$. The bracket and this replacement are bounded by $O(j/k)$. The affected intervals cost $O(j+1)$ against $g(x)/x$ since $g$ is a nonnegative periodic function of mean one with period negligible there. On $I$,
$$
 \ln(x/T^j x)=j\ln2-p_j(x)\ln3+O(j2^j e^{-U}).
$$
To evaluate each odd flag at date $r<j$, transport its weight to that date. Changing the resulting restriction $x\in I$ to $T^r x\in I$ costs $O((r+1)/k)$ after normalization, by the same endpoint bound. The comparison is exact away from those endpoints by the same product identity as in (8). Thus
$$
 J_j=j\ln2\,\mathcal H(g)-\tfrac{\ln3}2
           \sum_{r=0}^{j-1}\mathcal O(B^r g)+O(j^2/k).            \tag{9}
$$

By [the progression estimate (1)](odd-ap.md#1-the-estimate) with $\psi=g-1$, replacing $g$ by 1 in any mean costs $O(\sqrt{d\log^5(2d)/k})$. Also $\mathcal O(B^r1)=\mu+O(1/k)$ for $r\le D$. Indeed $B^r1$ has period $3^r$, is nonnegative of mean one, and the [finite trit comparison (3)](../atg/finite-flux.md#2-uniform-comparison-within-the-cap) applies on each octave. The difference between $\mathcal O(1)$ and $\mu$ is $O(1/k)$ by removing the initial powers of two as in [§5](odd-ap.md#5-shortcut-and-full-averages). Substitution into (9) gives
$$
 \sum_{y>0} R(y)h(y)W_L(y)/y
       = c\mu+O\left(\sqrt{d\log^5(2d)/k}\right).                \tag{10}
$$
Here the sum of the $j$ is exactly $M_D$, and $D/k$ is absorbed by the indicated error. Equations (6), (7) and (10) prove (2).

## 4. A larger removed interval

The argument in this section uses the [mixed Fourier moments theorem for fixed odd additive term $-1$](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1) and the [uniform cone mass](../research/arrival-kernel.md#1-two-clocks). Under those paper estimates we can replace $H/D$ in (2) by $o(1)$ for
$$
                H=D^{1.074},\qquad D\longrightarrow\infty .   \tag{11}
$$
This removes an interval longer than the input period by a superlinear factor in $D$. It still leaves most of the output period.

First, for any finite or infinite nonrepeating segment of $b\mapsto -T(-b)$ on positive integers let $N(Z)$ bound the number of its visits to $[1,Z]$, uniformly in the segment. We may take
$$
                    N(Z)\ll Z^{0.93085}.
$$
In fact let $Z=2^h$ with $h$ large, $r=\lfloor5h/3\rfloor$, $w=\lceil2\log_2 h\rceil$. Set aside the final $r$ entries of a finite segment. By Theorem 1 in the cited paper, at most $O(2^{0.93084h+0.989w})$ visited values in $[1,Z]$ have $\gamma p_i-i\ge-w$ through $r$, where $\gamma=\log_2 3$. Any other such value reaches at most $2^{h-w}$ within $r$ steps because its affine offsets are nonpositive. The time difference and the attained vertex specify the original occurrence in the segment. Thus the rest cost at most $rN(2^{h-w})$. Induction gives the stated bound since $r2^{-0.93085w}=o(1)$. Round up to a power of two. The use of a nonrepeating segment here is essential.

For each $m\le H2^D+1$, strip powers of two from $b_0=m+1$ to a positive odd value $z$. Count the successive gaps in the negative dynamics by $e_i=v_2(3z_i-1)$ with odd successors $z_{i+1}=(3z_i-1)/2^{e_i}$, $z_0=z$. For $E_r=\sum_{i<r} e_i$ take the **last** maximum of $E_r-\kappa r$, with $\kappa=8/5$. It exists since $E_r\le\gamma r+\log_2 z$. Call the odd state there $a$. The preceding reversed gaps satisfy the cone $P_i\ge\kappa i$, and every subsequent nonempty prefix has binary length less than $\kappa$ times its odd count. Extend through the last halving of a gap to get this also for partial gaps.

In each octave $[2^h,2^{h+1})$ the number of possible $a$ is $O(2^{\sigma h})$ with $\sigma=H_2(1/\kappa)<1$, by the first $h$ parity bits and the binomial bound. The parity bijection holds for $-1$ too, since shifting the input by $2^{h-1}$ preserves the first $h-1$ bits and then changes the state by an odd integer.

For each $a$, the harmonic weight of all $m$ giving that split is $\ll (D+\log H)/a$. To see this, fix the stripped power $v$ and the number $r$ of complete gaps to the split. The inverse word of clock $s$ has weight $A=3^r2^{-s}$, and
$$
 z=(a+V)/A,\qquad V=\sum_{i=1}^r 3^{i-1}2^{-P_i}.
$$
This uses the minus sign of the dynamics. The word is legal precisely at trit residue $-a$ in the positive inverse law. Take the positive odd representative of that residue modulo $3^r$ to apply the uniform bound on the sum of $A$ over such cone words. Each word determines at most one $m$, costing $1/m\le2^{1-v}A/a$. There are $O(D+\log H)$ possible $r$, by $z\ge2^{(\kappa-\gamma)r}a$. Sum in $r,v$. Thus for any fixed $A_0\ge2$ the splits $a>A_0$ cost
$$
             O((D+\log H)A_0^{\sigma-1})
$$
in harmonic weight.

For the remaining fixed $a$, before the split there can be only $O(\log(2H))$ dates with $b_j\le3H$. Indeed from an odd state $b_j$ with $s'$ binary steps and $r'$ gaps left to the split, $b_j\ge a\,2^{s'-\gamma r'}$ and $s'\ge\kappa r'$. From an even state count its remaining halvings first. After the split, a bounded orbit of $a$ reaches a fixed cycle on which $V_j$ grows geometrically per turn. It contributes only $O_a(\log(2H))$ dates with $b_jV_j<3H$. A nonrepeating orbit contributes $O(H^{0.93085})$ by the visit bound. Thus at (11) each such $m$ costs $o_{A_0}(D)$ dates, since $1.074\cdot0.93085<1$.

In (6) use these date counts on the small splits, and just $D$ on the other splits. The limsup is $O(A_0^{\sigma-1})$. Let $A_0\to\infty$. This proves (11). The argument does not give an effective rate.

## 5. Remaining sizes and checks

For a much shorter test on this same progression, the [stronger progression argument, (9)](../atg/odd-factor.md#6-a-shorter-remaining-sum-for-the-negative-progression) replaces the upper smoothing in (2) by a sharp upper endpoint of size at most a fixed power of $d$, with $k$ proportional to $D$. The [widened construction](lift-annulus.md) uses a different input and an explicit upper endpoint $O(D\,6^D)$. The signed estimate on genuine labels remains essential in either version.

The [script](checks/negative_lifts.py) evaluates (1) below $Hd$ by both positive forward enumeration and inverse recursion. At $(D,H)=(9,3)$ it finds 126 contributing visits and at most six for any one $m$. The reported signed and positive harmonic sums use units $2^{-48}$ with directed integer rounding, without $W_L$. On the altered map $3x-1$ at $D=3,m=1$, the path $6,3,4,2$ violates the lower bound $(d-1)/2$. With $3x+5$ the analogous test at $D=5,m=1$ gives $30,15,25,40,20,10$, again below the bound. Redirecting $5\mapsto7$ replaces the true lift $6,3,5,8$ by $6,3,5,7$ so the exact transfer already fails at the third step. The compatibility with the negative rule and its telescoping product are specific to the prescribed offset.
