# The cost of each small unit in the actual window

[Upper and cap corrections](cone-continuation.md) · [Clock lemma](arrival-kernel.md) · [Terminal trit input](../atg/odd-factor.md#2-extra-trits-while-observing-another-modulus)

**Boundedness. Paper diagnostic for the upper.** The remaining prices cannot be reduced by a power by claiming that each small record has exceptionally few arrivals. In fact each small unit record alone has the full estimated order of magnitude in the original overlapping matrix, even at the smallest allowed cap and even if all its early exits are removed. The same proof gives uniform control on trit tests for the arrivals into an arbitrary individual target.

## 1. Statement

Let $X=2^k,\ N=X/32,\ L\ge3X$, let $\tau$ be first exit above $L$ in the shortcut map, and use the [strict records and last-minimum split](record-cap.md#2-splitting-one-actual-trajectory) with $\kappa=317/200$. All probabilities refer to uniform cells of the true overlapping Hankel matrix. Uniformly for every sufficiently large $k$ and every record $a\in\mathcal R_L(X^{7/10})$ with $3\nmid a$,
$$
 \boxed{\displaystyle
    \Pr(k<\tau<\infty,\ \mathrm{split}=a)\asymp \frac1a .}          \tag{1}
$$
The constants here and below are independent of $L$ and $a$. This is a per-origin estimate for a growing range of finite targets. Summing and using the [improved upper](cone-continuation.md#4-the-linear-cap-and-a-stronger-upper) gives, for all $1\le H\le X^{7/10}$,
$$
 c\, C_L^\times(H)
 \ \le\ \Lambda_{k,L}
 \ \le\ C\big(C_L^\times(H)+H^{-0.0691}+X^{-0.0345}\big),\qquad
 C_L^\times(H)=\sum_{\substack{a\in\mathcal R_L(H)\\3\nmid a}}1/a . \tag{2}
$$
At $L\ge X^2$ the same holds with the **total** normalized squared error against the all-ones matrix in the middle, without the $X^{-0.0345}$ term. The lower uses no mixed moment hypothesis. The upper uses that input for its first exponent.

This proof uses a restriction at **both** ends of each inverse word. Keeping only the target-end restriction risks counting an earlier cap crossing. In the reverse direction, restricting every gap separately can lose an exponential factor.

## 2. Extra trits at the other end of a cone word

Use $P_i,A_i,U_i,V_i,z_i,M_r$ as in [the continuation proof](cone-continuation.md). For $A>0$ there is $\zeta_A>0$ such that for every $m\le\zeta_A r$,
$$
 \sum_s\sum_{b\bmod3^m}
 \left|M_r(P_r=s,z_r\equiv b\bmod3^m)-3^{-m}J_r(a,s)\right|
                 \ll_A(1+r)^{-A}.                                 \tag{3}
$$
This includes all terminal clocks and is uniform at a single positive odd target, even one in an atypical trit class.

First allow $d$ unrestricted gaps from a target $y$. For each $s$ and trit class $b$ the weighted row is
$$
 3^d\Pr_\nu(P_d=s,\ V_d=y-3^d 2^{-s}b\bmod3^{d+m}),
$$
where the independent gaps have law $\nu(g)=2^{-g}$, $g\ge1$. This follows directly from $z_d=(y-V_d)2^{P_d}/3^d$. The average over uniform $y\bmod3^{d+m}$ of the left side of (3) for these unrestricted rows equals the $\ell^1$ change in the joint law of $(P_d,V_d\bmod3^{d+m})$ on randomizing its top $m$ trits. At fixed clock the translation by $3^d2^{-s}b$ runs once over each extension of the prescribed lower digits. The [extra-trit estimate](../atg/odd-factor.md#2-extra-trits-while-observing-another-modulus) therefore gives $O_B(d^{-B})$ for any prescribed $B$, provided $m\le c_B d$. See also [the offset paper, Theorem 3](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=3).

Now take $l=\lceil\lambda r\rceil,\ d=r-l$, with $\lambda<1$ fixed sufficiently close to one. Impose the cone only through $l$. For a fixed prefix shift the total clock by $P_l$. The remaining row uses $y=z_l$ and the difference in (3) is unchanged by the shift. At each prefix clock $t\le10l$, the weights pushed to a given class modulo $3^{d+m}$ sum to at most
$$
                   C_\kappa 3^{-d-m}+2^{\gamma l-t},
$$
by spacing of the distinct integers $z_l$. Take $\lambda$ so that $(\kappa-\gamma)l>\gamma(d+m)$ for all large $r$ in the stated range. Thus through $10l$ the measure is majorized by $O_\kappa(l)$ times uniform. The remaining prefix clocks have exponentially small mass even after multiplying by $2^{d+1}$, by the [geometric exponential moment](arrival-kernel.md#2-the-clock-increment). Use $B>A+2$ in the averaged estimate.

Restore the cone through $r$. The effect on the two measures in (3) costs at most twice the mass removed. At first failure $j>l$ that mass is $O_\kappa(2^{r-j-\delta(\kappa-\gamma)j})$ by [the first-failure count](arrival-kernel.md#3-restoring-all-the-inequalities), $\delta=1-H_2(1/\kappa)>0$. Require also $1-\lambda<\delta(\kappa-\gamma)\lambda$. This proves (3) after decreasing $\zeta_A$ to satisfy both restrictions on $m$. Only fixed positive fractions are needed.

## 3. A middle cut with a bounded cost

For every fixed $\gamma<\kappa<2$, $J_\infty(a)=\lim_r\sum_sJ_r(a,s)$ is bounded below by a positive constant on all trit units. For clarity, uniform convergence follows from the summable increment in the [clock lemma](arrival-kernel.md#1-two-clocks). Each total at finite $r$ is periodic modulo $3^r$. Its uniform mean is exactly the independent geometric probability of $P_i\ge\kappa i$ through $r$, since each word selects one trit class and weighs $3^r2^{-P_r}$. These probabilities have a positive lower bound $p_0$: for small $\lambda>0$, $\mathbb E e^{-\lambda(g-\kappa)}<1$. After a sufficiently large initial gap the sum of all subsequent exponential bounds for failure is less than one.

Uniform convergence therefore gives some fixed cylinder modulo $3^l$ with $J_\infty$ bounded below throughout. At any unit $a$, choose $2\le e\le2\cdot3^l+1$ such that $(2^e a-1)/3$ belongs to the cylinder. This is possible since $2$ generates the units modulo $3^{l+1}$, by $v_3(4^{3^j}-1)=j+1$ from the binomial expansion. The gap $e$ followed by a cone from that site still obeys the original cone, proving the uniform lower bound. Thus by [the local estimate (3)](arrival-kernel.md#1-two-clocks) and Stirling, for every fixed $K>0$,
$$
    J_n(a,t)\gg_K n^{-1/2}\quad
                 (|t-2n|\le K\sqrt n,\ n\ \text{sufficiently large},\ 3\nmid a).
                                                                    \tag{4}
$$

In fact for $|s-2r|\le K\sqrt r$ and unit $a$, we have
$$
 \boxed{\displaystyle
 M_r\big(P_r=s,\ P_r-P_i\ge\kappa(r-i)\ (0\le i\le r)\big)
                         \gg_K r^{-1/2}.}                          \tag{5}
$$
Recall that $M_r$ already requires $P_i\ge\kappa i$ at every $i$. This is an order-sharp lower at fixed clock.

To see it choose $j=\lfloor\theta r\rfloor,\ n=r-j$, with $0<\theta<1/2$ fixed small enough that $j\le\zeta_2 n$. Extend each legal cone of $n$ gaps by $j$ gaps required to satisfy the cone **in both orders** at this new cut. Require also that the final $j$ gaps have sum $u$ in $|u-2j|\le K'\sqrt j$. As a function of the cut target $z_n$ the extension mass for any input clock is periodic modulo $3^j$ and bounded by $O(1)$ since the extension itself satisfies the forward-indexed inverse cone. An unrestricted pointwise estimate $2^j$ would invalidate the argument.

By (3) at $n$ the total weight with final clock $s$ equals
$$
 \sum_{|u-2j|\le K'\sqrt j}
       J_n(a,s-u)\Pr_\nu(P_j=u,\ \text{both orders satisfy the cone})
                      +O(n^{-2}).
$$
The average over the uniform target cancels the factor $3^j$ for each legal word. The two cone events are increasing in all gaps. Their joint probability is at least $p_0^2$ by positive association for independent coordinates. For a direct proof, condition on the last coordinate, use induction on the others and apply the nonnegative covariance of two increasing functions of one variable, obtained by subtracting their values at an independent copy. The variance of $P_j$ is $2j$, so a large fixed $K'$ keeps at least $p_0^2/2$ of total probability inside the stated band. Equation (4) gives a main term $\gg_K r^{-1/2}$.

Concatenating the two inverse cones gives the full inverse cone. For $i\ge n$ the forward-order requirement in (5) already holds. For $i<n$, a failure would require $|P_i-2i|$ or $|P_r-2r|$ to be at least $(2-\kappa)j/2$. The [exponential estimate (2)](cone-continuation.md#2-exponential-deviations-anywhere-on-the-path) bounds the loss by $O(2^{-cr})$. This proves (5).

## 4. Insert the words at the true split

For our $\kappa=317/200$ the [integer replay](../checks/cone_continuation.py) covers all $a\le150000$. Thus for sufficiently large $X$ every record has $a>10 C_\kappa$. Set $D=\log_2(X/a)\ge0.3k$. Choose integers $r$ in
$$
             |r-D/(2-\gamma)|\le\sqrt D
$$
for which there is an integer $s$ with
$$
                 5X/4\le Z=a\,2^{s-\gamma r}\le 3X/2 .
$$
There are $\gg\sqrt D$ such $r$, uniformly as $D\to\infty$. Indeed $\gamma$ is irrational, so a finite initial segment of its rotation is a net of mesh less than the length $\log_2(6/5)$ of the required interval. Every translate of that segment meets the interval. For these choices $s=2r+O(\sqrt r)$, and $s>k$ for sufficiently large $k$ since $2\cdot0.3/(2-\gamma)>1$.

Use (5) and take $x=z_r$ without initial twos. Then $9Z/10\le x\le Z$, so every such $x$ has full Hankel weight $1/X$. At every intermediate odd site,
$$
         z_i\le a\,2^{P_i-\gamma i}\le Z,
$$
using the reverse-order inequalities in (5). Intermediate even sites are at most $(3Z+1)/2<3X$. There is no premature exit. These inputs all arrive at $a$ after time $k$ and subsequently have the required first exit. The last minimum is exactly at $a$ by the cone and the forward strict test. In particular no two of the words in this construction, even at different $r$, count the same input.

At a fixed $(r,s)$ each word weighs $A_r=3^r2^{-s}=a/Z$, so its actual cell mass is $Z/(Xa)$ times that weight. Each of the chosen $r$ contributes $\gg 1/(a\sqrt D)$. Summation proves the lower half of (1), and the upper half is the [incoming bound (5)](record-cap.md#2-splitting-one-actual-trajectory).

## 5. Interpretation

The result rules out a possible way of reducing the unknown term in the stay upper. Even imposing a second, simultaneous descent condition from the window toward the record preserves enough mass to give (1). A proof via (2) must still remove the fixed unit records, or supply a bound which forces their removal. A nonunit has no such estimate because any odd predecessor would give a nonzero residue modulo three at the target.

For comparison, [the formal positive lower density theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L6-L9) is for a fixed target. Here the target varies, the contribution is assigned to a specified split, and the incoming paths stay below the actual cap. These paper estimates are separate from the [checked implication from the late fraction](../lean/ATG/LateStay.lean).
