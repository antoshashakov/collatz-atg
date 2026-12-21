# Counting arrivals with both clocks retained

[Application to boundedness](record-cap.md) · [Checks](../checks/arrival_kernel.py) · [Data](../evidence/arrival-kernel.json) · [Report](handoffs/arrival-kernel.json)

**Paper argument for review.** We give an upper bound on the mass arriving at **any one positive integer**, with an exact odd clock and an exact binary clock, when a specified family of reverse prefixes is required. The constants are independent of the target. We apply it at a cut chosen on each trajectory in [the finite cap estimate](record-cap.md). The argument does not assume escape or convergence.

## 1. Two clocks

Write $\gamma=\log_2 3$ and fix $\gamma<\kappa<2$. For a positive odd integer $a$, the forward odd map is $S(a)=(3a+1)/2^{v_2(3a+1)}$. For an inverse word of $r$ gaps $g_i\ge1$, let

$$
 P_i=\sum_{j=1}^i g_j,\qquad
 A_i=3^i 2^{-P_i},\qquad
 V_i=\sum_{j=1}^i3^{j-1}2^{-P_j}.
$$

At the target $a$, the word is legal when $a\equiv V_r\bmod3^r$ with powers of two inverted. The successive positive odd predecessors are $z_i=(a-V_i)/A_i$. Indeed the congruence at $r$ gives every earlier one, and at each step the integer $(2^{g_i}z_{i-1}-1)/3$ is positive and odd. Its exact valuation on the forward step is $g_i$.

Let $J_r(a,s)$ sum $A_r$ over legal words with $P_r=s$ and
$$
             P_i\ge\kappa i\qquad(1\le i\le r).
$$
The initial measure $J_0(a,\cdot)$ has mass one at zero. This prefix restriction is called the cone below. Let $\nu(s)=2^{-s}\mathbf1_{s\ge1}$, with convolution in the integer clock. For $B>0$ the following estimates hold uniformly in $a,r,s$.

$$
 \boxed{\quad
 \sum_s |J_{r+1}(a,s)-(J_r(a,\cdot)*\nu)(s)|
       \ll_{\kappa,B} (1+r)^{-B}.
 \quad}                                                     \tag{1}
$$

Consequently,
$$
 \boxed{\quad
 J_r(a,s)\ll_{\kappa,B}\frac{1}{\sqrt{1+r}}
        \left(1+\frac{|s-2r|}{\sqrt{1+r}}\right)^{-B}.
 \quad}                                                     \tag{2}
$$

There is also a uniform local approximation. With $J_\infty(a)=\lim_r\sum_sJ_r(a,s)$,
$$
        \sup_{a,s}|J_r(a,s)-J_\infty(a)\nu^{*r}(s)|\ll_\kappa(1+r)^{-1}.
                                                               \tag{3}
$$
No lower bound on $J_\infty(a)$ is needed.

The scalar cone split is from [Principia n-80477cea9b, Lemma 2](https://principia-math.com/api/ws/files/eeef1ac29fdc739c7cabc65c6be8e908#page=3). Here we keep the clock through the total variation argument and compare consecutive rows by **convolution**. A short final piece allows the use of a crude pointwise bound when restoring the restriction.

## 2. The clock increment

Write $\rho_d(z,s)$ for the unrestricted row, allowing all gap words. With gaps independent of law $\nu$, it is $3^d$ times the probability that $V_d=z\bmod3^d$ and $P_d=s$. Thus the total mass averaged over a period is one. Summing in $s$, the pointwise bound $\sum_s\rho_d(z,s)\le 2^d$ follows by induction. The legal first gaps have total weight at most $3\sum_{h\ge0}2^{-(2h+1)}=2$.

We use the [clock-preserving trit estimate](../atg/tao-clock.md), obtained there from [Tao, Lemma 7.2 and Proposition 7.3, (7.10)](https://arxiv.org/pdf/1909.03562#page=35). It gives, for every $D>0$,
$$
 3^{-d-1}\sum_{z\bmod3^{d+1}}\sum_s
 \left|\rho_{d+1}(z,s)-(\rho_d(z,\cdot)*\nu)(s)\right|
 \ll_D (1+d)^{-D}.                                           \tag{4}
$$
In fact replace the extra trit of $V_d\bmod3^{d+1}$ by a uniform trit while keeping its lower trits and $P_d$. Appending the independent last gap adds $3^d2^{-P_{d+1}}$, a translation of that extra trit conditional on both clocks. The replaced law is exactly the convolution on the right, with that trit uniform. Only **one** extra trit is used.

For large $r$ take $l=\lceil\lambda r\rceil$, with $\lambda<1$ a fixed number sufficiently close to one. First impose the cone only through $l$ in each row in (1). The suffixes being compared have lengths $d+1,d$ with $d=r-l$. For each prefix, convolve with the fixed prefix clock by translation. The sum of absolute differences is unchanged by this translation. We can therefore sum those differences over the projected values $z_l\bmod 3^{d+1}$.

Here are the uniform bounds for the prefix weights. On the cone
$$
 0\le V_l\le C_\kappa=\tfrac13\sum_{i\ge1}2^{-(\kappa-\gamma)i}.
$$
At fixed $P_l=s$, distinct prefixes give distinct $z_l$ since its forward trajectory determines the word. With $z_l$ fixed modulo $3^{d+1}$, the offsets are spaced by at least $A_l3^{d+1}$. Their total weight on this residue is at most $C_\kappa3^{-d-1}+A_l$. Choose $\kappa\lambda>\gamma$, so $A_l\le 2^{\gamma l-\kappa l}\le 3^{-d-1}$ for large $r$. Through $s\le10l$ this gives $O_\kappa(l)$ times the uniform probability measure. For larger clocks the **total** weight is at most
$$
 3^l\Pr(P_l>10l)\le3^l\,2^{-5l}(1+\sqrt2)^l
$$
by the half-exponential moment. Even after multiplication by $2^{d+2}$ this is exponentially small if $\lambda$ is sufficiently close to one. Equation (4) with a larger $D$ now gives the required bound for the temporarily relaxed rows.

## 3. Restoring all the inequalities

At a first failure $l<i\le r+1$ let $t=P_i$. Then
$$
 \kappa i-O(1)\le t<\kappa i,\qquad V_i=O_\kappa(1).
$$
There are only boundedly many possible $t$ for this $i$. Put $m=\lfloor t-\gamma i\rfloor=(\kappa-\gamma)i+O(1)$. At fixed $a,i,t$ all possible $z_i$ lie in an interval of length $O_\kappa(2^m)$. Every final segment of $j$ gaps of the inverse word has sum $<\kappa j$ by the first failure. In **forward** order, the first $m$ shortcut departures from $z_i$ thus contain more than $m/\kappa$ odd departures. To see this even for an incomplete gap, extend it through its last halving. The odd count stays unchanged.

One full interval of $2^m$ integers realizes every shortcut parity word of length $m$ once. With $H_2$ denoting binary entropy and $\delta=1-H_2(1/\kappa)>0$, there are at most $O_\kappa(2^{(1-\delta)m})$ such origins by the binomial bound. Each weighs $A_i\le2^{-m}$. All continuations together cost at most $2^{r+1-i}$ by the pointwise bound. Thus the **sum over all clocks** removed at this $i$ costs
$$
                   O_\kappa(2^{r+1-i-\delta(\kappa-\gamma)i}).
$$
Choose $\lambda$ also satisfying $1-\lambda<\delta(\kappa-\gamma)\lambda$. The sum over those failures is exponentially small. The same estimate applies to the shorter row convolved with $\nu$, whose convolution preserves the removed mass. This proves (1). The choice of $\lambda$ can be extremely close to one. The constants are asymptotic.

## 4. A local estimate and a summable tail

For each $a$ write $D_0=J_0$ and $D_j=J_j-J_{j-1}*\nu$ for $j\ge1$. Uniformly in $a$,
$$
 J_r=\sum_{j=0}^r D_j*\nu^{*(r-j)},\qquad
 \sum_{j,t}(1+j+t)^B |D_j(t)|\ll_{\kappa,B}1                   \tag{5}
$$
for every fixed $B$. In the second expression the indices are nonnegative. Through $t\le10j$ apply (1), and beyond it use $|D_j(t)|\le(3^j+3^{j-1})\nu^{*j}(t)$ and the exponential estimate of §2. For example multiplying the exponential moment by a fixed polynomial in $j$ still costs an exponentially decreasing bound at $10j$. In particular the total mass limit in (3) exists.

For $h\ge1$, $\nu^{*h}(s)=\binom{s-1}{h-1}2^{-s}$ for $s\ge h$, and it vanishes at other integers. We use the following elementary bounds, also valid with changed constants at $h=0$:
$$
 \nu^{*h}(s)\ll_B(1+h)^{-1/2}
     \left(1+\frac{|s-2h|}{\sqrt{1+h}}\right)^{-B},
 \qquad
 \sup_s|\nu^{*h}(s+1)-\nu^{*h}(s)|\ll(1+h)^{-1}.
$$
For the first, Stirling's inequalities on $3h/2\le s\le3h$ give a Gaussian majorant with prefactor $O(h^{-1/2})$. Outside, a fixed small positive or negative exponential tilt of $\nu$ gives exponential decay in $s+h$ on its corresponding side. For the difference, use the consecutive ratio $s/(2(s-h+1))$ in the central range and the exponential tails elsewhere.

For $j\le r/2$, the first bound applied to $s-t$ at $h=r-j$ gives the desired decay in (2) at cost $O_B((1+j+t)^B)$ by the triangle inequality. For $j>r/2$ the possible extra loss from the prefactor is $O(\sqrt{1+j})$. In both cases use (5). For (3) and $j\le r/2$, compare the translate of $\nu^{*(r-j)}$ by $t$ with its convolution with $\nu^{*j}$. The difference bound costs $O((t+2j)/(1+r))$. Sum by (5), bounding the terms with $j>r/2$, including the omitted total mass, by absolute summability with a larger weight. This gives (3).

## 5. Precisely the summations needed

For real $D$ bounded below by a fixed constant and any fixed $C>0$,
$$
 \sum_{\substack{r,s\ge0\\ |s-\gamma r-D|\le C}}J_r(a,s)\ll 1,
 \qquad
 \sup_s\sum_{\substack{r\ge0\\|s-\gamma r-D|\le C}}J_r(a,s)
       \ll (1+D_+)^{-1/2}.                                      \tag{6}
$$
The constants may depend on $\kappa,C$ and the lower bound for $D$. For fixed $r$ there are boundedly many $s$. If $D$ is large, the range $r\asymp D$ contributes a sum of translated tails of width $\sqrt D$ and height $1/\sqrt D$ around $D/(2-\gamma)$. Outside, take $B>4$ in (2) since the displacement is comparable to $D+r$. This also handles bounded $D$ by discarding bounded $r$. At fixed $s$ only boundedly many $r$ occur and the same pointwise bounds suffice.

The argument changes if the upper inequality $\kappa<2$ is dropped. At $\kappa=2$ the cone is a zero-drift survival event under the geometric law. The exponential cost in §3 vanishes. No endpoint claim is made.

## Context

Mali's local literature searches on cone clocks, prescribed targets and ternary origin laws pointed to [n-f3feb3caae](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-f3feb3caae), [n-3682918bba](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3682918bba) and related clock estimates. Compare also the [unrestricted clock trace](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6f5ca702ba). The assertions here concern the uniform restricted inverse row at every positive target, followed by a bound on the original finite stay matrix. No priority or Lean verification is claimed.
