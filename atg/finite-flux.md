# A finite signed upper uniform over the trit coefficients

**Paper result for boundedness.** This gives a finite version of the [trit linear program](trit-flux.md) before taking any trace limit. One may choose a signed function after seeing the first exits, or concentrate a nonnegative function entirely on one trit class. The proof compares a signed sum on odd inputs to a *positive* integral of actual finite-cap labels. No vanishing upper on that integral is known here.

## 1. Statement

Use $X=2^k$, $N=X/32$, $L\ge3X$. For $T(2a)=a$, $T(2a+1)=3a+2$, put $\tau_L(x)=\inf\{j\ge0:T^jx>L\}$, with value infinity if absent. Let
$$
 \Lambda_{k,L}=\Pr\{k<\tau_L(i+j)<\infty\},
 \qquad X\le i<2X,\qquad 0\le j<N
$$
with uniform independent choices. This is the [actual squared late error divided by $XN$](../research/late.md). Give a start the finite weight
$$
 W_L(x)=
 \begin{cases}
  0,&\tau_L(x)=\infty,\\
  \prod_{0\le j<\tau_L(x),\ T^jx\ {\rm odd}}
         \dfrac{3T^jx}{3T^jx+1},&\tau_L(x)<\infty .
 \end{cases}
$$
In particular it is 1 above $L$. The simple-path estimate in [the inverse trace, §2](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path) gives $c_0\mathbf1_{\tau_L<\infty}\le W_L\le\mathbf1_{\tau_L<\infty}$ with an absolute $c_0>0$. An exit forbids a repetition before it. The odd product includes the departing step of the first crossing.

Write $Q=3^n$, take a signed trit function $g$ on period $Q/3$ with mean 1 and let $h=Ag-g$ for the [fair odd inverse operator](trit-flux.md#1-the-upper-bound). Set
$$
 S_g(R)=\sum_{1\le y\le R,\ y\ {\rm odd}} h(y)W_L(y)/y .
$$
For each $A'>0$ there is a fixed $c_{A'}>0$ such that, uniformly for $2\le n\le c_{A'}k$ and all sufficiently large $k$,
$$
 \boxed{\qquad
 \Lambda_{k,L}
   \le C S_g(2^{k/4})+O_{A'}(k^{-A'}\langle|g|\rangle).
 \qquad}                                                        \tag{1}
$$
The coefficient $C$ is an absolute positive constant. In particular, for nonnegative functions of mean 1 the error is independent of their maximum. For the reduced range $n\le\sqrt k$ every fixed power is available as $k\to\infty$.

There is an absolute constant $C_1$ such that for the same range
$$
 \boxed{\qquad
 \Lambda_{k,L}
 \le C_1\left(
      \sum_{1\le y<Q,\ y\ {\rm odd}} \frac{h(y)_+}y
                      + n\,\langle|h|\rangle\right)
         +O_{A'}(k^{-A'}).
 \qquad}                                                        \tag{2}
$$
The first sum can be replaced by the one with signed products $h(y)W_L(y)$ and a suitable absolute coefficient on the penalty as in §5. There is also a version allowing separate short trajectories at each representative. The cost in (2) uses no paths at all. A feasible sequence with right side tending to zero would give [boundedness by the Lean criterion](../research/late.md). With the [rank-$N/16$ prefix approximation](../research/late.md#2-an-actual-integral-approximation), add its vanishing power error. The denominator and divisible-error exponents remain zero.

## 2. Uniform comparison within the cap

We use [the entropy argument for the total clock](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here). Its proof of (4) also gives, for each desired rate $r^{-B}$, some fixed $a_B>0$ allowing $l\le a_Br$ extra trits. Indeed choose $j>2B+3$ iterations of the displayed deficit bound. After at most $j$ steps each remaining length is at least $0.02^j r$ for $r$ large. Choose $a_B$ so that
$$
 \gamma (1+a_B/0.02^j)<1.7\cdot0.95,\qquad\gamma=\log_2 3 .
$$
All required margins then hold, and summing the deficits over at most $r$ trits followed by Pinsker gives the desired estimate.

Consequently for every $B>0$ there is $d_B>0$ such that whenever $n\le d_B l$ and $l\le k/2+2$, each mean-zero trit function $\psi$ of period $Q$ satisfies
$$
 \sup_{2^l\le Z\le2^{l+1}}
 \left|\sum_{\substack{2^l\le x<Z\\x\ {\rm odd}}}
            \psi(x) W_L(x)/x\right|
   \ll_B (1+l)^{-B}\langle|\psi|\rangle.                          \tag{3}
$$
Take $l\ge1$ integral. This is the [short progression comparison](trit-flux.md) with $r=\lfloor l/8\rfloor$ odd dates, discarding total clock above $l/2$. Choose $d_B$ small enough for the preceding entropy margin and for $2^{l/2}\ll 2^{0.9l}/Q$. Every retained trajectory is internal up to the comparison, since each intermediate value plus one is at most $2^{l+1}(3/2)^{l/2}<L$ for large $k$. Thus the weights of the suffixes still match exactly, irrespective of their later exits. Single endpoints can be changed at cost $O(2^{-l} Q\langle|\psi|\rangle)$. These observations prove (3) with the same rounding and truncation bounds.

## 3. The finite boundary identity

For real $v$ put $R=2^v$ and
$$
 F(v)=\sum_{1\le x\le 2^v} W_L(x)/x,
 \qquad
 F_o(v)=\sum_{1\le x\le 2^v,\ x\ {\rm odd}} W_L(x)/x .
$$
Let $Z$ have the two values $-1,\gamma-1$ with equal probability. For any fixed $B>0$ and $n\le d'_B k$ with $d'_B>0$ sufficiently small,
$$
 F(v)-\mathbb E F(v+Z)
       =S_g(2^v)+O_B(k^{-B}\langle|g|\rangle)
 \qquad(k/4\le v\le k/2).                                       \tag{4}
$$

Expand $Ag$ in $S_g$. Each branch is indexed by the odd integer $x=(2^b y-1)/3$ with $e(x)=b$, $Ux=y$. For $b\le b_0=\lfloor k/16\rfloor$ every contributing $x$ and its first odd departure are below $L$, so $W_L(x)/x=(3/2^b) W_L(y)/y$. The subtracted $g$ term is over $x\le R$, also below the cap through this odd departure. At a fixed $b\le b_0$, convert both terms to the same odd $y$. Their difference is
$$
 3\cdot 2^{-b}
 \sum_{\substack{(3R+1)2^{-b}<y\le R\\y\ {\rm odd},\ 2^b y\equiv1\bmod3}}^{\pm}
       g((2^by-1)/3)\frac{W_L(y)}{y}.                             \tag{5}
$$
A reversed interval denotes minus the sum with endpoints interchanged. The two large-gap tails are bounded in absolute value by $O((1+k)2^{-b_0}\|g\|_\infty)$. For $Ag$ sum the geometric weights directly. For $g$ use $x=(2^by-1)/3\ge 2^b y/6$ and $y\le(3R+1)2^{-b}$. This is exponentially small against $\langle|g|\rangle$ by reducing $d'_B$.

In (5) the multiplier including the indicator has period $Q$, mean $1/3$ and mean absolute value $\langle|g|\rangle/3$. Replace it by its mean by (3) on the required octaves of exponent at least $3k/16-O(1)$. The total error is $O_B(k^{-B}\langle|g|\rangle)$ because $\sum_b(1+b)2^{-b}<\infty$. Dropping the $+1$ in the lower threshold costs $O(k/R)$ after averaging, by the length and location of the interval change. Restore the exponentially small tails of the averaged expression. This gives
$$
 S_g(2^v)=\sum_{b\ge1}2^{-b}
       (F_o(v)-F_o(v+\gamma-b))
                  +O_B(k^{-B}\langle|g|\rangle).
$$
All heights here are at most $L$, so $W_L(2x)=W_L(x)$ where needed. Hence
$$
 F_o(v)=F(v)-\tfrac12F(v-1),\qquad
 \sum_{b\ge1}2^{-b}F_o(v+\gamma-b)=\tfrac12F(v+\gamma-1).
$$
This proves (4).

## 4. Replacing the signed boundary by a positive mass

Equation (3) also gives
$$
 S_g(2^v)=S_g(2^{k/4})+O_B(k^{-B}\langle|g|\rangle)
 \quad(k/4\le v\le k/2),                                        \tag{6}
$$
by summing with exponent $B+2$ and using $\langle|Ag-g|\rangle\le2\langle|g|\rangle$. Throughout, reduce the fixed constant allowed in $n/k$ when increasing the comparison exponent.

Let $Z_i$ be independent copies of $Z$, $P_i=\sum_{a=1}^i Z_a$ with $P_0=0$, and $\sigma=\inf\{i\ge1:P_i<0\}$. Put
$$
 \theta=\mathbb E 2^{Z/2}=\frac{1+\sqrt3}{2\sqrt2}<1 .
$$
Then $\Pr(\sigma>i)\le\theta^i$ and $-P_\sigma\in(0,1]$. For $v=k/4$ or $k/4+1$ telescope (4) along this walk until $\sigma$. Each increment of $F$ over a length at most 1 is bounded by an absolute constant. Visits with $v+P_i>k/2$ have expected total $O(2^{-k/8})$ by summing $2^{-(k/2-v)/2}\theta^i$. At those visits use the trivial increment bound and $|S_g(2^{k/4})|\ll\langle|g|\rangle$ from (4). At all other visits use (6) as well. This proves
$$
  \mathbb E[F(v)-F(v+P_\sigma)]
       =(\mathbb E\sigma) S_g(2^{k/4})
                         +O_B(k^{-B}\langle|g|\rangle).            \tag{7}
$$
The left side is nonnegative and dominates $\tfrac12(F(v)-F(v-1))$, by the event that the first increment is $-1$.

The [delayed cap comparison](../rigidity/cap-flux.md#2-changing-the-cap-at-a-delayed-date), as applied in [the finite trace, §4](../inverse/finite-trace.md#4-returning-to-the-actual-finite-cap), bounds $\Lambda_{k,L}$ by a constant times
$$
 \int_{k/4-1}^{k/4} 2^{-w}
    \sum_{2^w\le x<2^{w+1}}\mathbf1_{\tau_L(x)<\infty}\,dw
$$
plus $O_B(k^{-B})$. Indeed the random ladder interval is contained in this fixed interval. Each contributing weight integrates to at most $1/(x\ln2)$. By the simple-path bound the integral is at most a constant times $F(k/4+1)-F(k/4-1)$, since endpoints of zero integration length do not matter. Apply (7) twice. This proves (1).

## 5. Shorter sums and grouping by actual exits

In $S_g(2^{k/4})$ split the range above the first block $1\le x<Q$ at $2^{C_2 n}$, where $C_2$ is an absolute integer large enough to apply (3) with $B=2$. Below this split the cost is at most $(1+C_2 n\ln 2)\langle|h|\rangle$ by summing complete periods with the trivial weights, including any end fragment by absolute values. Above it (3) gives $O(\langle |h|\rangle)$ by summation. If the split exceeds the original cutoff just use the first estimate. We have $Q\le2^{k/4}$ by our choice of constants.

We can remove the dependence on $\langle|g|\rangle$ from the remaining power error. Let $P$ denote conditional averaging over lifts to modulus $3^{n-1}$. On trit functions,
$$
 g=\rho_{n-1}-\sum_{j=0}^{n-2}P A^j h,\qquad
 \langle|g|\rangle\le1+(n-1)\langle|h|\rangle .                   \tag{8}
$$
To verify this, expand $A^{n-1}g-g$ by telescoping and project. For a word of $n-1$ independent fair gaps the image of a uniform trit input $z$ is $V_{n-1}+3^{n-1}2^{-s_{n-1}}z$. Its low $n-1$ trits are independent of $z$, so $P A^{n-1}g=\rho_{n-1}\langle g\rangle$. Both averaging and $A$ contract the mean absolute norm.

We conclude, for some absolute $C_3$,
$$
 \Lambda_{k,L}\le C
 \left(\sum_{\substack{1\le y<Q\\y\ {\rm odd}}}
        \frac{h(y)W_L(y)}{y}+C_3 n\langle|h|\rangle\right)
        +O_{A'}(k^{-A'}).                                       \tag{9}
$$
This implies (2). The constants are not evaluated here. In (9) one may bound $W_L$ after transporting signed coefficients along any chosen **internal** partial path. To do this, for each $y$ choose a finite shortcut time $t_y\le\tau_L(y)$. Let $\beta_y$ be the product of the odd weights before that time. Group by $z=T^{t_y}y$. Since $W_L(y)=\beta_yW_L(z)$, the signed sum in (9) is at most
$$
    \sum_z\left(\sum_{y:\ T^{t_y}y=z} h(y)\beta_y/y\right)_+ .
$$
Delete inputs proved never to exit this cap, and retain the signed sum without taking a positive part on any group already outside the cap. This is an upper on the **actual finite error**, so a path known to be bounded but leaving the cap cannot simply be omitted. The unrestricted stopping rule in [the limiting version](trit-flux.md#free-choice-of-a-stopping-date) concerns a different weight.

## 6. An exact identity on all integers

The shortcut version has no discarded large gaps. Set
$$
 \begin{split}
 J_g(R)&=\sum_{1\le x\le R}g(x)W_L(x)/x,\\
 (Dg)(x)&=g(2x),\\
 (Ng)(y)&=\tfrac12g(2y)+
      \tfrac32\mathbf1_{y\equiv2\bmod3}g((2y-1)/3).
 \end{split}
$$
Here $N$ inside $Ng$ denotes an operator, separately from the window length. For every $R\ge1$ with $2R\le L$ and $B=(2R-1)/3$,
$$
 \boxed{\quad J_{Ng-g}(R)
       =\tfrac12(J_{Dg}(R)-J_{Dg}(B/2))
          -(J_g(R)-J_g(B)).\quad}                               \tag{10}
$$
Indeed the odd inverse contributes the sum over odd $x\le B$ with coefficient $g(x)$, since $W_L(x)/x=(3/2)W_L(Tx)/(Tx)$ there. Remove the even terms of $J_g(B)$ using $W_L(2x)=W_L(x)$. The remaining even inverse gives $\tfrac12J_{Dg}(R)$ directly. The bound $2R\le L$ suffices, and can be weakened to $B\le L$ because the direct even term never needs to be rewritten.

Take $M$ even, $R=3M/2$, $v=\log_2 M$. For $g=1$ the odd cutoff $M-1/3$ can be replaced by $M$ exactly. Thus
$$
 \frac12\sum_{y\le3M/2}(3\mathbf1_{y\equiv2\bmod3}-1)W_L(y)/y
                  = F(v)-\mathbb EF(v+Z).                       \tag{11}
$$
For $M$ the least even integer at least $2^{k/4}$, equations (4) and (6) with the constant function show that (11) can replace $S_g$ in (1), with error $O_{A'}(k^{-A'})$. The all-integer sign has period **three**.

In fact (1) holds with $J_{Ng-g}(3M/2)$ for every $g$ in §1. Subtract (10) for the constant function. The short relative intervals on the right have endpoints between $M/3$ and $2M$. Split $x=2^a u$ with $u$ odd. For $a\le k/16$ the multiplier $g(2^a u)-1$ has mean zero with the same mean absolute value as $g-1$. The same holds with $Dg-1$. Apply (3) on a bounded number of octaves for each $a$, reducing the fraction $n/k$ as necessary. The coefficients $2^{-a}$ sum to 2. The remaining terms cost $O(2^{-k/16}Q\langle|g|\rangle)$ by the trivial harmonic bound, since the interval ratio is bounded. This proves the claimed replacement. When $g$ is a mean-one impulse on one class modulo $3^{n-1}$, the two positive terms in $Ng$ prescribe respectively one class modulo $3^{n-1}$ and one modulo $3^n$.

## 7. Checks and related work

[Exact Python checks](finite_flux.py) give [these outputs](finite-flux.json). With $L=3072$, period nine and $R=128,256$, the direct large-plus-small gap sum has both signs across the nine impulses. At $R=256$ its mean exceeds $0.0268$, although the mean through three gaps is below $-0.0212$. The code verifies the short-gap identity (5) before any averaging. A sign check on a few gaps would be unsafe.

For (10) the code checks four cutoffs and nine impulses at $L=1536$. It gets no mismatches on the specified map. Keeping the operator fixed and changing the odd dynamics gives 6 mismatches for $3x-1$, 11 for $3x+5$ and 15 for a planted increasing odd ray from 5. Each modified odd step uses weight $3x/(2T(x))$ in this check, so the factor on its actual edge still holds. The ray rounds even images of the original odd rule down to the preceding odd value along that one path. Its weights may exceed one. These controls test the arithmetic matching in (10). They do not test any asymptotic estimate on the modified maps.

Mali's local combined search for *Collatz signed cutoff harmonic trit cap* found the [signed source truncation](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-8ae6137863#n-8ae6137863) and [fixed-count Fourier and clock estimates](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-6c8ada1e30#n-6c8ada1e30). The former already uses the centered residue sign of (11), with a different summable weight and a net boundary potential. The latter has stronger trit ranges in its setting. The argument above uses the elementary total-clock estimate in the [trit comparison](trit-flux.md), together with the indicated cap and trace results. No priority claim is made for the sign or clock estimate.

**Outstanding obligation.** A useful estimate must bound one of the signed sums from **above** by a quantity tending to zero. Both signs in (11) depend on genuine exit components. The identity alone places them at the scale of the unknown late mass. Neither finite checks nor positivity after averaging force cancellation.
