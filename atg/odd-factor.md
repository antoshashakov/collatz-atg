# An elementary estimate for sparse progressions below the cap

**Boundedness, paper argument.** We can test the actual first-exit weights on each individual progression modulo $d3^h$ on one octave $[Y,2Y)$ with an error smaller than any specified inverse power of $\log Y$, even when $d3^h$ is a small fixed power of $Y$. For the [negative lifts](../rigidity/negative-lifts.md) this puts the unresolved signed sum in a band of length $O(\log d)$ on the log scale. Its required saving is still open.

**Prior work.** Mali's combined search for *Collatz odd moduli Syracuse finite factors affine trit equidistribution* returned [the fixed-count analysis](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6c8ada1e30) and [*Syracuse offsets at the entropy threshold*](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3682918bba), here called the [offset paper](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7). Its [Theorem 3](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=3) already supplies a stronger mixing theorem with marks, larger trit ranges and better dependence on the requested power. One can apply that theorem directly below. We give a separate elementary derivation in our range. The key simplification is that conditioning on a finite factor costs essentially **no additional entropy deficit** in a short trit extension. We then need only the finite-modulus part of the offset paper's scalar argument and no Subspace Theorem. The [stationary-chain proof](../rigidity/odd-ap.md) gives an independent route to a square-root estimate.

## 1. The finite label estimate

Write $T(2x)=x$, $T(2x+1)=3x+2$ and let $W_L$ be the [first-exit weight](finite-flux.md#1-statement). We also permit the infinite product $W$ from [the limiting formula](trit-flux.md#1-the-upper-bound). For each $A>0$ there is an effective $c_A>0$ such that the following holds for $Y\ge2$, $Q$ odd, $1\le Q\le Y^{c_A}$ and $L\ge Y^{3/2}$. For any function $f$ of period $Q$ and mean zero, any $Y\le Z\le2Y$,
$$
  \left|\sum_{Y\le x<Z}\frac{W_L(x)}x f(x)\right|
   +\left|\sum_{\substack{Y\le x<Z\\ x\ {\rm odd}}}\frac{W_L(x)}x f(x)\right|
  \ll_A (\log Y)^{-A}\langle|f|\rangle .                           \tag{1}
$$
In particular $Q\mathbf1_{x\equiv b\bmod Q}-1$ costs at most 2 in the mean norm, irrespective of $b$. The unweighted sums with $W_L$ in place of $W_L/x$ have the same bound multiplied by $Y$. Section 5 proves (1) from the word estimate below. There is no assumption of independence between the initial arithmetic progression and the terminal label.

## 2. Extra trits while observing another modulus

For independent gaps $G_i$ of law $2^{-e}$ on $e\ge1$ use
$$
    s_i=\sum_{j\le i}G_j,\qquad V_r=\sum_{i\le r}3^{i-1}2^{-s_i},
    \qquad P=2^{s_r}V_r,\qquad \gamma=\log_2 3 .
$$
All denominators are powers of two, so the values make sense modulo every odd integer. For each $A>0$ there exists $\eta_A>0$ such that for $d$ prime to six, $\log_2 d\le\eta_A r$ and $0\le l\le \eta_A r$, the joint law of
$$
             (s_r,\ V_r\bmod 3^{r+l},\ V_r\bmod d)
$$
changes in total variation by $O_A(r^{-A})$ upon replacing the top $l$ trits by independent uniforms. **Keep** the finite factor $V_r\bmod d$ unchanged in this comparison.

Here are the details, with entropy in bits. For a digit $i$ let $e_d(r,i)$ be its deficit from $\gamma$ conditioned on lower trits, the clock and $V_r\bmod d$. If $\gamma k+\log_2 d\le1.8r$ then
$$
                \sum_{i\le k}e_d(r,i)\ll\log(2r).                 \tag{2}
$$
Indeed $s_r,P$ recover all gaps by [stripping last terms](singular-bands.md#6-a-one-sided-estimate-inside-the-transition-window), with joint entropy $2r$. The clock costs $O(\log(2r))$. With $s_r=p$ fixed, the two residues determine $P$ modulo $M=3^k d$. Given these residues the remaining entropy is at most that of $\lfloor P/M\rfloor$ before the residues were observed, at most
$$
       (p-\log_2 M)_+ +\log_2(1+\mathbb E[V_r\mid s_r=p])+\log_2 e .
$$
This uses the entropy maximum for a geometric variable with prescribed nonnegative mean. On averaging, the last two terms cost $O(\log(2r))$ since $\mathbb EV_r=r/3$. The first costs $2r-\log_2 M+O(1)$ by the exponential lower tail of the clock. Thus the two residues together contain at least $\log_2 M-O(\log(2r))$ bits given the clock. Subtracting at most $\log_2 d$ for the observed finite factor proves (2).

For $0<a<\min(r,i)$ both [deficit inequalities](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here) remain valid,
$$
 \begin{aligned}
 e_d(r,i)&\le e_d(r-a,i-a),\\
 e_d(r,i)&\le C e_d(a,i)\,e_d(r-a,i-a).
 \end{aligned}                                                     \tag{3}
$$
For the first reveal the whole first block of $a$ gaps. For the second reveal each block's clock and residue modulo $d$ and its own lower trits through $i-1$ and $i-a-1$ respectively. These data determine the original conditioning information in the split $V_r=V_a+3^a2^{-s_a}V'_{r-a}$. The remaining digits add independently modulo three after a unit multiplication and known carry. Their entropy deficits are comparable to squared Euclidean distances from uniform, and those distances multiply up to constants under convolution. This proves (3) after averaging the independent data.

As in the earlier argument take $a_0=\lfloor0.95r\rfloor$, $J=\lfloor0.02r\rfloor$ and use (3) for $a=a_0+j$, $0\le j\le J$. With $r'=r-a_0-J$, averaging the first factor by (2) gives
$$
     e_d(r,r+i)\ll\frac{\log(2r)}r\,e_d(r',r'+i)
            \qquad(1\le i\le l)
$$
whenever $\gamma(r+l)+\log_2 d\le1.8a_0$. Indeed the first factor is at most $e_d(a_0,r+i-j)$ and the second at most $e_d(r',r'+i)$. For $m=\lceil 2A+5\rceil$ iterations it suffices to take $\eta_A=10^{-3}(0.02)^m$ and $r$ sufficiently large. Summation over $i$, the entropy chain rule and Pinsker's inequality give the claimed variation bound. No information about the finite marginal being close to uniform entered this proof.

## 3. Removing dependence on the finite input

The following is the unmarked finite case of the [offset paper, Lemma 4 and its proof](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=4). We use two-bit cells, a single long wait and direct averaging of a cosine. As always $(d,6)=1$. For some absolute $\kappa>0$, if $\log_2 d\le r/16$, then for each $\xi\ne0\bmod d$,
$$
   \sum_p\left|\mathbb E\left[
       \mathbf1_{s_r=p}\exp(2\pi i\xi V_r/d)\right]\right|
       \ll r^{-\kappa}.                                          \tag{4}
$$
The character uses the representative of $V_r$ in the finite group, including for nonprimitive frequencies.

Generate gaps by positions of successes in independent fair bits. Expose counts $B_j$ in successive disjoint pairs of bits, indexed from $j=0$, and put $K_j=\sum_{i<j}B_i$. The first $2\lfloor r/4\rfloor$ bits occur strictly before the stopping bit. Conditional on the counts of these pairs and all subsequent bits, the clock is fixed. Each pair with $B_j=1$ independently chooses the earlier or later bit. Their phase difference is
$$
    \alpha_j=c_j/d,\qquad
    c_j\equiv \xi\,3^{K_j}4^{-j-1}\pmod d,\quad -d/2<c_j<d/2 .
$$
The left side of (4) is therefore at most the expectation of the product through these pairs of factors $F_j=|\cos(\pi\alpha_j)|$ if $B_j=1$ and 1 otherwise. Each $c_j$ is nonzero and known before pair $j$.

Call a position large if $|\alpha_j|>1/32$. Its conditional expected factor is at most a fixed $\theta<1$. Paths with at least $m$ large positions in a fixed horizon cost at most $\theta^m$ in expected product. Keep the first $m$ such factors, and condition successively at the last selected start and the preceding starts, dropping each requirement that a later start be reached once its factor is removed. Consecutive positions which are both small satisfy
$$
                     4c_{j+1}=3^{B_j}c_j,
$$
since the difference is divisible by $d$ and smaller in absolute value. Thus a run of $m+1$ small positions requires $4^m\mid c_j$ at its start.

Scan the first $\lfloor r/8\rfloor$ positions for the first $j$ with $\ell=\lfloor v_2(c_j)/2\rfloor\ge r^{1/3}$. If there is none, the run bound gives $\gg r^{2/3}$ large positions, which suffices. Otherwise $\ell\le r/32$ and we may wait $\ell$ pairs and use the next
$T=\lfloor(\log_2 r)/32\rfloor$ positions after the wait, with one extra pair for the final test. All are inside the original horizon for large $r$. Drop the factors before and during the wait. Given the history before $j$, the count $W$ during the wait has law $\operatorname{Bin}(2\ell,1/2)$, independent of all following pairs.

Write $c_j=4^\ell 2^v z$ with $v=0,1$ and $z$ odd. If $D_t$ is the count in the first $t$ pairs following the wait, then for $1\le t\le T$ the phase at $j+\ell+t$ satisfies
$$
 \alpha_{j+\ell+t}\equiv
   \frac{c_j3^{W+D_t}}{d\,4^{\ell+t}}
   -\frac{[2^v z 3^{W+D_t} d^{-1}]_{4^t}}{4^t}\pmod1.             \tag{5}
$$
Here brackets mean least nonnegative residue. Subtraction in the numerator makes ordinary integer division exact and keeps the correct class modulo $d$. The first term is exponentially small in $\ell$ except on an event of exponentially small probability, since $W\le1.1\ell$ off such an event and $D_t\le2T$. The cosine factors change by at most $\pi$ times the phase changes.

For the second term replace $W\bmod 4^T$ by a uniform residue. Its variation cost is $O(4^T/\sqrt\ell)$, by grouping the unimodal binomial masses into blocks of length $4^T$ and bounding the sum of their oscillations by twice the largest atom. The powers of 3 modulo $2^a$ for $a\ge3$ run through precisely the residues congruent to 1 or 3 modulo eight. This follows from $v_2(3^{2^j}-1)=j+2$ for $j\ge1$. Hence, conditional on the low $v+3$ bits of $2^v z3^W d^{-1}$, all higher bits through precision $2T$ are uniform. Fix the pairs after the wait. For $t\ge3$, exposing the next two bits gives four equally spaced possibilities modulo one for the second fraction in (5), because multiplication by $3^{D_t}$ is odd. At a position with count one the mean absolute cosine over these four points is at most $1/\sqrt2$ by its mean square. Average the factors backwards in $t$ and then over the independent future pair counts. The result is bounded by
$$
   \left(\frac{1+1/\sqrt2}{2}\right)^{T-2}
       +O(4^T/\sqrt\ell+T e^{-c\ell}).
$$
Here the test uses $3\le t\le T$, with $D_t$ counting pairs strictly before the tested pair. This proves (4) uniformly at the selected start.

Dividing a block into $J$ consecutive blocks of comparable gap lengths improves the exponent in (4) to $J\kappa$ for $\log_2 d\le r/(32J)$, with a constant depending on $J$. Indeed sum the absolute masses with the whole vector of block clocks fixed first. In each new block the incoming frequency has been multiplied by the unit $3^b2^{-p}$ determined by the earlier lengths and clocks. Apply (4) from the last block backwards. Forgetting the individual clocks can only reduce the sum.

## 4. A joint estimate with the exact clock

First, for any $A>0$ and $\log_2 d\le c'_A r$ one has
$$
       \sum_p\max_{t\bmod d}
       \left|d\,\Pr(s_r=p,V_r\equiv t\bmod d)-\Pr(s_r=p)\right|
                         \ll_A r^{-A}.                            \tag{6}
$$
Use three consecutive blocks of lengths between $r/4$ and $r/2$, the first and third for smoothing and the middle for (4). For a smoothing block of length $b$, let $u_p^*(t)=d\Pr(s_b=p,V_b\equiv t\bmod d)$. For $\log_2d\le r/8$, the counting argument of [the offset paper, (3)](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=2) gives
$$
     \sum_p\|u_p^*\|_2^2\le2\mathbb E(d\,2^{-s_b}+V_b)
                        = 2(d\,3^{-b}+b/3).
$$
Indeed for each numerator at clock $p$ there are at most $1+P/d$ no larger numerators in the same class. Count both orders with probability weight $2^{-2p}d$. Up to $10r$ this gives $\sum_p\|u_p^*\|_2=O(r)$, and the rest costs exponentially little by $\|u_p^*\|_2\le\sqrt d\Pr(s_b=p)$ and $\mathbb E(4/3)^{s_b}=2^b$.

Fix the two outer clocks and denote the outer Fourier coefficients by $a_\xi,c_\xi$, with the normalized counting convention. Denote the middle Fourier coefficients at clock $p$ by $b_{p,\xi}$. In the Fourier product, the middle frequency is $\sigma\xi$ for a fixed unit $\sigma$ and the final frequency is $\tau_p\xi$ for a unit allowed to depend on $p$. Fourier inversion, summing over clocks before taking bounds, thus costs at most
$$
 \begin{aligned}
 \sum_{\xi\ne0,p}|a_\xi b_{p,\sigma\xi}c_{\tau_p\xi}|
  &\le
  \left(\sum_{\xi\ne0,p}|a_\xi|^2|b_{p,\sigma\xi}|\right)^{1/2}
  \left(\sum_{\xi\ne0,p}|c_{\tau_p\xi}|^2|b_{p,\sigma\xi}|\right)^{1/2}\\
  &\ll_J r^{-J\kappa/2}\|a\|_{\ell^2}\|c\|_{\ell^2}.
 \end{aligned}
$$
Use (4) with $J$ blocks for the first factor and the middle clock probability bound for the second. The zero frequency is exactly the reference mass. Summing both outer clocks costs $O(r^2)$ by Parseval and the preceding density bound. Choose $J\kappa/2\ge A+2$ to prove (6).

We now get the following joint comparison. Write $Z_b=V_r\bmod3^b$ for this statement. For $0\le h\le c''_A r$ and $\log_2 d\le c''_A r$ with a sufficiently small positive $c''_A$,
$$
 \sum_p\max_{t\bmod d}\sum_{z\bmod3^{r+h}}
  \left|d\,\Pr(s_r=p,Z_{r+h}=z,V_r\equiv t\bmod d)
          -3^{-h}\Pr(s_r=p,Z_r=z\bmod3^r)\right|
                    \ll_A r^{-A}.                                \tag{7}
$$
Choose $a=\lfloor\eta_A r/4\rfloor$ and $b=r-a$. Write $V_r=V_b+3^b2^{-s_b}V'_a$. First resample the $a+h$ trits of $V_b$ above the bottom $b$, retaining its finite factor and clock, by §2. Here $c''_A$ is small enough that $a+h\le\eta_A b$ and (6) applies to $a$ gaps. For each choice of the first clock and finite factor and the second clock, a requested final finite residue fixes the second finite residue uniquely. The cost of the resampling in the norm of (7) is at most its summed absolute error times
$$
        \sum_{p'}\max_{t'} d\Pr(s'_a=p',V'_a\equiv t'\bmod d)
                           \le 1+O_A(a^{-A})
$$
by (6). Indeed translation by each possible second offset preserves the sum of absolute values over $z$, and the maximum here allows the target to depend on both clocks.

After resampling, adding the second offset does nothing to the trit law. Its finite residue can therefore be replaced by an independent uniform via (6), with error $O_A(a^{-A})$ in (7). The resulting trit law with the total clock differs from the actual one at depth $r$ followed by $h$ fresh trits by $O_A(r^{-A})$ by the same resampling at depth $r$. This proves (7).

## 5. Transferring to actual positive integers

Let $Q=3^h d$, $(d,6)=1$. For the odd-input part of (1) compare two arbitrary odd progressions $x\equiv c,c'\bmod2Q$. Take $r=\lfloor(\log_2 Y)/8\rfloor$ odd departures, each followed by its full halving string, and retain total clocks $p\le (\log_2 Y)/2$. The omitted starts have proportion exponentially small in $\log Y$ in the full octave normalization $Y/Q$. This follows by the geometric clock tail and the parity bijection through $\lfloor(\log_2 Y)/2\rfloor+1$ bits, with total rounding $O(\sqrt Y)$.

On each retained word the odd endpoint is on the progression of period $2\cdot3^r Q$ with residue
$$
          y\equiv V_r+3^r2^{-p}c\pmod{3^r Q},
$$
and in the interval $[3^r2^{-p}Y+V_r,\,3^r2^{-p}Z+V_r)$. Use the reversed order of the gaps for $V_r$. Input words have model probabilities $2^{-p}$, unchanged on reversal. By (7) the joint model law of $p$ and the endpoint residue differs by $O_A(r^{-A})$ in variation from one independent of $c$. Indeed the second term translates only the resampled trits and the finite uniform factor. We take $c_A$ sufficiently small that (7) applies and $Q\le Y^{1/10}$.

Couple these laws to match clock and residue off this error. For each matched pair the terminal progression is identical and the endpoint intervals cost only $O(1)$ sites in symmetric difference, since $0<V_r\le(3/2)^r$. As in [the trit comparison](trit-flux.md), the matched sums can be weighted by $2^p$ to undo the model word probability. This costs $O(\sqrt Y)$ for endpoint losses, and unmatched words cost $O_A(r^{-A}Y/Q+\sqrt Y)$. All retained paths stay below the cap by $T^j x+1\le(3/2)^j(x+1)$ and above $\sqrt Y$ by $T^j x\ge x/2^j$. Thus their initial weight products are $1+O((\log Y)/\sqrt Y)$, while the terminal values agree at matched sites. This proves the progression comparison for sums of $W_L$ on every indicated subinterval. Sum against $f$ using its zero mean and apply partial summation.

For all positives, split $x=2^j u$ with $u$ odd. Up to $j\le(\log_2 Y)/4$ apply the odd estimate at $Y/2^j$ to $f(2^j u)$, reducing the final $c_A$ by a factor two if necessary. The interval is internal and $W_L(2^j u)=W_L(u)$. For larger $j$ the inputs are multiples of a fixed power of two above $Y^{1/4}$. By direct progression counting their unweighted cost is $O((Y^{3/4}+Q)\langle|f|\rangle)$. This proves (1).

## 6. A shorter remaining sum for the negative progression

Use [the shortcut identity (10) and the constant upper (11)](finite-flux.md#6-an-exact-identity-on-all-integers). Write $B$ for the operator denoted by $N$ there. Let $X=2^k$, $N=X/32$, $L\ge3X$, $M$ the least even integer at least $2^{k/4}$ and $R=3M/2$. For **any** mean-one $G$ of odd period $q\le 2^{c'_A k}$ with a sufficiently small positive $c'_A$, we have
$$
 \Lambda_{k,L}\le C\sum_{y\le R}(BG-G)(y)W_L(y)/y
                +O_A(k^{-A}\langle|G|\rangle).                  \tag{8}
$$
In fact subtract the constant case in the shortcut identity. Only boundedly many intervals between $M/3$ and $2M$ remain, with multipliers $G(x)-1$ and $G(2x)-1$. Both have mean zero and norm at most $2\langle|G|\rangle$. Apply (1). Equivalently, the even crossings of $R$ charge $R<x\le2R$ and the odd crossings charge $(2R-1)/3<x\le R$ in the opposite direction.

Take odd $D\to\infty$, $d=2^D-1$, $m_D=D(D+1)/2$, $g=d\mathbf1_{x\equiv-1\bmod d}$. Put
$$
 G=\frac1{m_D}\sum_{j=1}^D\sum_{r=0}^{j-1} B^r g,\qquad
 h=BG-G=\frac1{m_D}\sum_{j=1}^D(B^j g-g).
$$
This $G$ is nonnegative of mean one on period $3^{D-1}d$. Choose $k=\lceil C_A D\rceil$ for a fixed sufficiently large $C_A$. Then for $1\le H\le D$,
$$
 \boxed{\quad
 \Lambda_{k,L}\le C\sum_{Hd\le y\le R}h(y)W_L(y)/y
                  +O_A(H/D+D^{-A}).\quad}                       \tag{9}
$$
Indeed [the negative-lift bound (6)](../rigidity/negative-lifts.md#2-the-negative-arithmetic) charges only $O(H/D)$ below $Hd$. Its proof uses the actual first $D$ low bits of $md-1$ agreeing with those of $-m-1$ and the telescoping reciprocal sum in the negative dynamics. It puts no constraint on $k$ besides the present size requirement. Here the single cap can be $3X$ throughout. The interval remaining in (9) ends at a **fixed power of the input period**, and uses a sharp cutoff. Also $d$ is a fixed positive power of $X$ up to bounded factors.

This bound still needs a signed estimate on genuine labels. In particular a nonpositive liminf for the sum on the right along some choices with $H=o(D)$ would force the normalized squared late error $\Lambda_{k,L}$ to tend to zero on a subsequence. The [formal implication and integral prefix approximation](../research/late.md) then give boundedness, with rank at most $N/16$, zero denominator and divisible-error losses, and a vanishing additional norm error. We do not obtain that liminf. Arbitrary terminal values need not satisfy the progression estimate or the boundary identity.

[Exact checks](odd_factor.py) · [Results](odd-factor.json) · [Handoff](handoffs/odd-factor.json)

The arithmetic checks include 107,136 instances of (5) and three boundary sums on the specified map. With $D=5$, $H=4$, $R=1536$, $L=6144$ the full signed sum is between $-0.028287$ and $-0.028286$. These are small cutoffs for testing identities. They are outside the asserted asymptotic regime of (9). The script keeps the genuine transfer while changing the weights to those of $3x-1$, $3x+5$ and the [ray planted at 5](finite-flux.md#7-checks-and-related-work). Each change breaks the identity on at least one test, but equality on some small cutoffs persists.
