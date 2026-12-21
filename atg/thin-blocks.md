# A smaller cost for short blocks of prescribed trit inputs

**Boundedness, paper estimate.** In the [spectral upper](spectral-penalty.md), individual trit residues remain expensive. For a block of consecutive residues, including a short block next to $-1$, we can now use both savings of that argument simultaneously. This gains an extra factor of $n^{1/4}$ over its §6.

## 1. Statement

Use $Q=3^n$, $X=2^k$, $L\ge3X$ and the [first-exit weight](finite-flux.md#1-statement) $W_L$. Let
$$
 I=\{a+bd:0\le b<M\}\pmod Q,\quad
 1\le M\le Q,\quad 3\nmid d,\qquad
 h_I=\frac QM\mathbf1_I-1.
$$
For all sufficiently large $k$ and $2\le n\le c k$ with an absolute $c>0$ sufficiently small,
$$
 \boxed{\quad
 \left|\sum_{\substack{Q\le x\le2^{k/4}\\x\ {\rm odd}}}
           h_I(x)\frac{W_L(x)}x\right|
    \ll \min\left\{n,\ n^{1/4}\sqrt{Q/M}\right\}.
 \quad}                                                         \tag{1}
$$
Thus the cost is $o(n)$ as soon as $n^{3/2} M/Q\to\infty$. In particular this covers a fraction of residues of order $n^{-4/3}$, with no dependence on their location or the invertible step. It gives no saving for $M=1$. In [the signed upper (2)](spectral-penalty.md#1-the-bound) one may charge any term $v=\sum_I c_I h_I$ by
$$
      \sum_I |c_I|\,\min\left\{n,\ n^{1/4}\sqrt{Q/|I|}\right\}.
$$
The actual late-error and rank implications there are unchanged.

## 2. Fourier coefficients along powers of two

On the exact conductor $q=3^j$, let $f$ be the part of $h_I$ at that conductor. For $p\ge1$ put
$$
    C_p=\sum_{\alpha\ {\rm of\ conductor}\ q}
             |\widehat f(\alpha)\widehat f(2^p\alpha)|,
    \quad C_0=\|f\|_2^2,\quad C_{-p}=C_p .
$$
The key is that, for $q\ge\sqrt M$ and $P\le(\log_2 M)/4$,
$$
        \sum_{|p|\le P} C_p\ll q/M .                             \tag{2}
$$
The estimate applies even at full conductor. Make the permutation of frequencies $u\mapsto du\bmod q$ and label the new coordinates by $0<|u|\le(q-1)/2$. This permutation commutes with doubling. By the geometric sum the absolute coefficient is bounded by
$$
           a(u)=\min\{1,H/|u|\},\qquad H=q/M.
$$
In particular $\sum_u a(u)^2\ll H$ for every $H>0$. For $0\le p\le P$, first sum over $|u|<q/2^{p+1}$ where $2^p u$ does not wrap. The bound there is
$$
       \sum_{u\ne0} a(u)a(2^p u)\ll H(1+p)2^{-p},
$$
extending the same formula for $a$ to all nonzero integers. Split at $H2^{-p},H$. The middle range costs at most $O(H2^{-p}(1+p))$ by the harmonic sum, with the obvious truncation at one. The last range uses the tail of $\sum_{u\ge1}u^{-2}$.

The wrapped range costs, by Cauchy–Schwarz and the permutation property,
$$
  O\left(\left(H^2 2^p/q\right)^{1/2}H^{1/2}\right)
       =O\left(H\sqrt{2^p/M}\right).
$$
Here $q\ge\sqrt M$ keeps the split above a constant, with small $M$ absorbed into the bound. Summing both costs over $p$ proves (2).

## 3. Applying both savings

The bound $O(n)$ follows from [the finite tail estimate](finite-flux.md#5-shorter-sums-and-grouping-by-actual-exits), since $\langle|h_I|\rangle\le2$. We can therefore assume $M\ge\sqrt Q$ and $n$ large. As in that argument, the portion above $Q2^{C_2 n}$ costs $O(1)$ for a sufficiently large **absolute** $C_2\ge1$, while the first interval $[Q,2Q)$ costs $O(1)$ by periodicity. Use the blocks $[Q2^s,Q2^{2s})$ at $s=1,2,4,\ldots$, cutting off the last as needed. Reduce $c$ if necessary so that $Q2^{2s+1}\le2^{k/2}$ whenever $s\le C_2n$.

For a large $s$ take $m=\lfloor s/(128 C_2)\rfloor$ and average the odd dates $m\le r\le2m$. We can assume $m\ge1$, since bounded $s$ are immediate. In particular $8m\le(\log_2 M)/4$. The smaller constant in the choice of $m$ is harmless in the [transport and complete-period arguments](spectral-penalty.md#4-transport-from-a-finite-interval). They need $m\asymp s$ and $m\le s/32$ with absolute constants.

Split off all conductors $q<\sqrt M$ at once. This is conditional expectation modulo the largest power of three below $\sqrt M$. As each such class receives within one of its expected number of members, the contribution per block is $O(s/\sqrt M)$. On a single remaining conductor $q=3^j$ use the operators $D_r=B_{J_r}f$ of [the averaging proof](spectral-penalty.md#5-a-second-gain-from-choosing-the-number-of-odd-steps). As there, $J_r$ can be any subset of $[r,4r]$ and we write $p_b(t)$ for the conditional clock probability at the bottom word $b$. The conditional Fourier calculation there improves to
$$
 \mathbb E[|D_r|^2\mid b]
   \le\rho_r^2\sum_{t,t'\in J_r}p_b(t)p_b(t') C_{t-t'}
   \ll \rho_r^2(q/M)\max_t p_b(t).                              \tag{3}
$$
In fact the transformed frequency for each fixed clock $t$ is $2^t\alpha$. Expanding the square in Parseval, two clocks pair only at input frequencies related by $2^{t-t'}$. Taking absolute values of their phases gives the first inequality. For each difference, the product of the two probabilities summed over the allowed pairs is at most the largest conditional probability. Apply (2) with $P=4r$ to get (3).

Restrict to $\rho_r\le2\rho_m$ as in that proof. The discarded mass is $O_B(m^{-B}\sqrt{q/M})$ for each $B$, because $\|f\|_1\le\|f\|_2\ll\sqrt{q/M}$. Divide the retained functions by $\sqrt{\rho_m}$, interpreting zero numerators with zero denominator by zero. They are orthogonal over $r$ by the mean-zero last trit. Their squared norms are $O(m^{-1/2}q/M)$ by (3) and [the conditional clock bound](spectral-penalty.md#2-the-clock-stays-dispersed-after-seeing-the-ternary-residue). The mean absolute value of the average of the original $D_r$ is therefore $O(m^{-3/4}\sqrt{q/M})$.

The real interval comparison in the same proof costs a factor $O(s)$, with negligible endpoint errors. The resulting $O(s^{1/4}\sqrt{q/M})$ sums geometrically first over the conductors and then over $s$. This yields (1). No claim of smoothing a single impulse follows.

## 4. Checks and a limitation

[Integer verifier](thin_blocks.py) · [Bounds](thin-blocks.json) · [Handoff](handoffs/thin-blocks.json)

At $Q=3^{10}$, $M=8192$, $d=37$ and $q=Q$, the sum in (2) for $|p|\le3$ is at most $9.936355 H$. The check rounds each coefficient majorant upward to a multiple of $10^{-8}$ and uses integer arithmetic thereafter. It also verifies the permutation in §2. Neither this number nor the other four finite checks is used as a universal constant.

The earlier [single negative root test](../rigidity/spectral-test.md) explains a limitation even before examining positive representatives. If $P_k$ denotes conditional averaging modulo $3^k$ on the trit ring, lifting $h_I$ unchanged for $k>n$, then
$$
 \sum_{k\ge1}(2/3)^k\|P_k h_I\|_\infty
 \ll 2^n/M .
$$
Indeed the class counts in §3 give $\|P_k h_I\|_\infty\le3^k/M$ for $k\le n$ and $Q/M$ thereafter. For blocks of relative size at least $n^{-3/2}$ the right side is exponentially small. The negative root test requires the corresponding sum to be at least one for a full residual $Ag-g$ with mean-one $g$. Thus a trial using just these blocks cannot make its absolute cost small. They can still be combined with a thin exceptional part paid in mean norm. The [binary first-period example](binary-impulses.md) explains why that part should be combined before positive charges are taken.

The clock estimate and arithmetic dependence on $3x+1$ are the ones proved in the [spectral comparison](spectral-penalty.md), including its local literature searches and [altered-map checks](finite-flux.md#7-checks-and-related-work). All statements concern the finite actual exit weights. The normalized squared error on the $X$ by $N=X/32$ window would vanish if the sum of the signed first term and all tail costs vanished along an unbounded sequence. Equivalently for that limit one may use the integral rank-$N/16$ approximation with its vanishing additional norm error and zero denominator and divisible-error exponents. The [formal late criterion](../research/late.md) then gives boundedness. That final estimate remains open.
