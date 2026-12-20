# Positive-density predecessors inside the input bound

**Paper deduction using the public positive-density construction.** Let $T$ denote the shortcut map. Fix any odd positive integer $a$ prime to three. For all sufficiently large $X$ there are at least $c_a X$ distinct starts $n\le X$ that visit $a$ before ever exceeding $X$, for some $c_a>0$. One may simultaneously require a visit at a time

$$
 \frac{\log_2 X}{1-\tfrac12\log_2 3}
    +O\!\left(\sqrt{\log X\log\log X}\right).
 \tag{1}
$$

The constant and the starting height may depend on $a$. Earlier visits are allowed. In particular the count remains positive after doubling distinct odd starts into $[X,2X)$ with a cap of $2X$. No unproved orbit outcome is used.

This is an additional conclusion from the **particular predecessors in the proof** of the [general positive-density theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L7-L60). A lower bound for an unspecified set of unrestricted predecessors alone would not justify the cap or time limits. The argument below is on paper. The extra conclusion is not claimed as a checked Lean theorem.

[Application to relative error](../research/ones.md) · [Free low-rank representatives](relative-volume.md) · [Exact checks](relative_volume.py) · [Report](handoffs/prefix-cap.json)

## 1. What is extracted from the predecessor proof

The links below refer to one fixed public revision of the Lean sources. Here $Y$ is a large dyadic integer. We require a set $\mathcal S_Y$ of at least $cY$ distinct odd starts in $[Y/32,Y)$, with a path from each start to a **fixed** odd seed $r$ followed by a fixed path to $a$. Up to the seed, each path is a concatenation of the following blocks in forward order. Describe one block in reverse, beginning with its parent $x_0$ and ending with its child $x_d$.

* The block has parameter $b\ge2^{80}$ and $x_0\ge16^b$. Its length in odd transitions is $d\le1.6b$.
* Its reverse gap word $e_1,\dots,e_d$ satisfies $e_i\ge1$ and $3x_i+1=2^{e_i}x_{i-1}$. Each $x_i$ is a positive odd integer. Write $A=\sum_i e_i$.
* Put $v=\lfloor3b/5\rfloor$, $M(t)=\lceil t\log_2 3\rceil$ and $R=2v-M(v)-2\lfloor b/100\rfloor$. There exist $0\le u\le2R$ and $0\le K\le0.011b$ with
$$
 0\le A+M((b-d)_+)+R-2b-M((d-b)_+)-u\le K. \tag{2}
$$

### Source audit

1. The [singleton construction and terminal mass](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L11-L60) use $b_0=2^{80}$, a fixed nonreturning odd seed $r$ reaching $a$, and the schedule $16+\lfloor j/100\rfloor$. In the [public counting proof](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPredecessorCount.lean#L35-L80) take the physical parameter called $X$ there to be $Y/32$. Keep its finite set of good terminal sources **before** enlarging it to all ordinary predecessors. The [mass-to-source bound](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetTerminalCensus.lean#L212-L228) gives $(Y/32)\eta\le P|\mathcal S_Y|$ for fixed positive $\eta,P$. The [source window](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetTerminalCensus.lean#L9-L25) gives the asserted location. The fixed path from $r$ to $a$ survives passage to shortcuts because $a$ is odd.
2. The [path definition](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideGeometricFullTerminalCount.lean#L97-L169) appends one inverse incidence at a time. Each incidence has the [selected depth and crossing constraints](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideBoundedOvershootPhysicalIncidence.lean#L116-L172) and its chronological valuation word is [the reverse of the chosen root-side word](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideBoundedOvershootPhysicalIncidence.lean#L285-L353). This gives the displayed gap relation. The [singleton state](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricCoreBackwardMean.lean#L432-L455) and [packet lower bound](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideGeometricFullTerminalCount.lean#L56-L59) give the starting floor and $16^b$ parent bound.
3. The [width, horizon, shift range and hit](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricBalancedCrossingRate.lean#L11-L41), [selected depths](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricBalancedCrossingAffineDensity.lean#L142-L150), [balanced total](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/CommonZBalancedChainFirstEntryEnergyNoRate.lean#L119-L130) and [overshoot](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricFirstCrossingPhysicalShell.lean#L13-L17) give (2), using that the word has length $d$. A [unit child](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideUniformFloorUnitChildState.lean#L298-L339) uses the middle shift $u=R$. The [last shift](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideCommonFloorFullTerminalPhysical.lean#L150-L173) lies in $[0,2R]$ and uses $K=1$. The [floor update](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/Geom2ShiftedWideSymmetricRootSideUniformFloorUnitChildState.lean#L421-L448) gives $b_{j+1}=b_j+\lfloor b_j/100\rfloor$, so $b_j\ge2^{80}+j$ and $16+\lfloor j/100\rfloor\le0.011 b_j$.

These are the only external predecessor inputs needed below. In particular no independence is imposed on the words attached to the selected starts.

## 2. A deterministic bound from any intermediate state

Let $\gamma=\log_2 3$, so $1.58<\gamma<1.586$. We have $R\le0.233b$, and (2) gives

$$
 0.18b\le A-\gamma d,\qquad A\le3.2b .
$$

For the first inequality use $(2-\gamma)b-R-1$. For the second use $2b+0.6\gamma b+1+R+K$. For prefix sum $A_j$ of the reverse word,

$$
 x_j=\frac{2^{A_j}}{3^j}\left(x_0-\sum_{i=1}^j\frac{3^{i-1}}{2^{A_i}}\right).
$$

The sum is less than $3^d<x_0/2$. Consequently $\log_2(x_d/x_0)\ge0.17b$ and the number $A$ of forward shortcuts of this block is at most $19\log_2(x_d/x_0)$. Complete blocks telescope. For an intermediate odd point $x_j$ within a block we also have

$$
 \log_2 x_j\ge \log_2 x_0-1-(\gamma-1)d
                    \ge\tfrac34\log_2 x_0 .
$$

The rest of this block takes at most $3.2b\le0.8\log_2 x_0$ steps, and preceding blocks in the reverse construction take at most $19\log_2 x_0$ steps in total. An intermediate even point can first be halved to the next odd point at cost at most its own binary logarithm. Thus from **any** state $z$ encountered before the seed the remaining shortcut time to $r$ is at most $28\log_2 z$. After that there is only the fixed tail to $a$.

## 3. Preserving a positive proportion while bounding peaks

Here is an elementary passage estimate, in the spirit of [the first failed stage count](../rigidity/cut-flow.md#2-polynomial-cost-of-stopping-short). Work with the entire population $1\le y\le Y=2^k$ when charging exceptions. Put $H=2^{\lceil\sqrt k\rceil}$. Starting from $R_0=Y$, pass successively between dyadic thresholds

$$
 R'= \max(H,2^{\lfloor0.9\log_2 R\rfloor})
$$

until $H$ is reached. At each stage use at most $p=\log_2 R$ steps from the first arrival at or below $R$, with the original start used at the first stage. If the next threshold is already reached, the stage takes no time. The total allowed time is at most $10k$.

For a uniform input $z$ in $[1,R]$, the first $p$ shortcut parities are independent fair bits by the parity bijection. Write $s_i$ for the number of odds in the first $i$ steps. The fraction failing

$$
 |s_i-i/2|\le 3\sqrt{p\ln k}\quad(1\le i\le p)
$$

is at most $2p k^{-18}$ by the binomial exponential bound and the union bound. On success
$T^i z\le R3^{s_i}/2^i+(3/2)^i$ by induction, hence the next threshold is reached because $\gamma/2<0.9$ and $p\ge\sqrt k$. On stages after the first, even the largest intermediate value is bounded by $Y^{0.9+o(1)}<Y$.

For later stages the arrival law need not be uniform. If $z$ is the first arrival at or below $R$ at time $t\le10k$ from a start $y\in[Y/32,Y)$, and $j$ counts odd steps, then the exact formula gives

$$
 y\le 2^t z /3^j
   =y\prod_{i<t,\ T^iy\ {\rm odd}}\left(1+\frac1{3T^iy}\right)
 \le y\exp(10k/(3R)).
$$

For fixed $t,z$ this allows $O(1)$ values of $j$, since the candidate lies between $Y/32$ and $2Y$. Each gives $O(1+kY/R)$ possibilities for $y$. Thus each exceptional arrival costs at most $O(k^2Y/R)$ original starts. Summing this times $2p k^{-18}R$ over the stages gives $o(Y)$ excluded starts. This argument uses the whole prefix at once. It avoids any resampling assumption after stopping.

On the first stage the slope $3^{s_i}/2^i$ is a nonnegative mean-one martingale. The same affine estimate and stopping at its first crossing show that at most $2Y/M$ starts can exceed $MY$ by time $k$ for fixed $M\ge2$ and large $k$. Choose $M>8/c$, with $c$ from §1. After removing all exceptions we retain at least $cY/2$ distinct members of $\mathcal S_Y$.

Each retained path reaches $z\le H$ before or at the fixed seed since $r\le H$ eventually. Its remaining time is at most $28\log_2 H+O_a(1)$ by §2. All remaining heights are at most $(H+1)(3/2)^{28\log_2 H+O_a(1)}=Y^{o(1)}$. Thus the path through $a$ stays below $MY$.

### Time and transfer to the prescribed prefix

At the first arrival at $H$ the value is in $(H/2,H]$. Up to that time $t$, the accumulated odd count differs from $t/2$ by $O(\sqrt{k\ln k})$ since the square roots of the stage lengths sum to $O(\sqrt k)$. The exact multiplicative formula above with $R=H$ gives
$\log_2(y/z)=(1-\gamma/2)t+O(\sqrt{k\ln k})$. The left side is $k+O(\sqrt k)$. Add the remaining time and take $Y$ to be the largest dyadic at most $X/M$. Since $Y>X/(2M)$ this proves (1) and the claimed positive count within the same prefix. The original sources are odd, so doubling each to its first position in $[X,2X)$ is injective. The extra number of steps is bounded in terms of $M$ and the new prefix of halvings stays below $2X$.

## 4. Consequence for both finite labels and the missing upper estimate

Let $L\ge3X$ be arbitrary. A fixed nontrivial cycle supplies an odd unit $a$ on that cycle, whose forward path is bounded independently of $X$. For all large $X$ the starts in §3 hitting $a$ therefore have $c_L=0$. A fixed unbounded orbit likewise supplies an odd unit $a$ with unbounded forward path, and all those predecessors have $b_L=0$. In both cases the construction for the target $1$ gives a positive proportion of the opposite colour. These proportions are uniform in the cap.

It follows that $\|H_X(c_L)-\mathbf1\|_F=o(\sqrt{XN})$ on **one unbounded sequence with any chosen $L\ge3X$** would suffice for no nontrivial cycle. The analogous conclusion holds for the stay bit and unbounded orbits. Indeed the [finite counting argument](../research/ones.md#a-finite-estimate-with-no-unknown-constants) rules out a positive fraction of failures in the prefix. The [alternative clock and trit derivation](../atg/linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test) treats the cycle cap by a different method. The new input here uses the interior of the public predecessor construction. The cited Lean theorem about the cycle criterion still has its own cap quantifiers.

The theorem also applies to any fixed low witnesses carrying opposite labels for each member of a sequence of locally invariant colourings. It does not certify a positive proportion for targets varying with the octave. It does not construct a small-error table. The [relative-volume argument](relative-volume.md) applies this distinction to arbitrary representatives.

**Literature context.** Mali’s local searches included "Krasikov Lagarias predecessor count inverse tree lower bounds 0.84" and "Collatz natural density optimal logarithmic time first passage positive density fixed target". See [Krasikov–Lagarias (2003)](https://doi.org/10.4064/aa109-3-4) for earlier difference inequalities and [Shaik, Theorem 1.1](https://shaikidris.github.io/polylog/paper/) for a related time and height estimate with a growing target. Here the target is fixed and the counted proportion need only be positive. No priority claim is made.
