# A smaller penalty for selected trit tests

**Finite upper on actual late exits.** A character of a high trit modulus can be compared with zero at any real size above that modulus by a growing factor. This includes characters whose conductor is too high for full randomization of the residue. The comparison extends to sums of characters with a cost for coincidences along powers of two. It gives an $n^{3/4}$ penalty in a Fourier norm and can be combined with the linear mean penalty in the [finite trit test](finite-flux.md). It does not give a sublinear coefficient for every residue impulse in mean norm.

## 1. The bound

Use $X=2^k$, $N=X/32$, $L\ge3X$, $Q=3^n$ and the [finite first-exit weight and late fraction](finite-flux.md#1-statement) $W_L,\Lambda_{k,L}$. For a function $h$ on $\mathbb Z/Q\mathbb Z$ of mean zero take
$$
 \widehat h(\alpha)=Q^{-1}\sum_{0\le x<Q}h(x)e^{-2\pi i\alpha x},
 \qquad \alpha\in Q^{-1}\mathbb Z/\mathbb Z,\qquad
 \mathcal D(h)^2=\sum_{\mathcal O}
        \left(\sum_{\alpha\in\mathcal O}|\widehat h(\alpha)|\right)^2 ,
$$
where $\mathcal O$ runs over the orbits of multiplication by 2 on the nonzero frequencies. Each orbit consists of a single conductor, by the order of 2 modulo powers of three. The proof only needs a partition preserved by doubling. The norm dominates $\langle |h|\rangle$ by Parseval and Cauchy–Schwarz.

For integer $s\ge1$ assume $Q2^{2s+1}\le2^{k/2}$. Then, for all sufficiently large $k$,
$$
 \boxed{\quad
 \left|\sum_{\substack{Q2^s\le x<Q2^{2s}\\ x\ {\rm odd}}}
               h(x)\frac{W_L(x)}x\right|
       \ll s^{3/4}\mathcal D(h).
 \quad}                                                         \tag{1}
$$
Any terminal cutoff in this interval is allowed. The bound is independent of the conductor relative to $s$. Without cancellation the same argument by periods only gives $O(s\langle|h|\rangle)$.

Take $g$ of mean one on the trit ring of period $Q/3$, and $h=Ag-g$ for the [odd inverse operator](trit-flux.md#1-the-upper-bound). For every $A'>0$, some $c_{A'}>0$ and $2\le n\le c_{A'}k$, one obtains
$$
 \boxed{\quad
 \Lambda_{k,L}\le C\left(\sum_{\substack{1\le y<Q\\y\ {\rm odd}}}
              h(y)\frac{W_L(y)}y+C_0 \inf_{h=u+v}
           [n\langle|u|\rangle+n^{3/4}\mathcal D(v)]\right)
             +O_{A'}(k^{-A'}).
 \quad}                                                         \tag{2}
$$
Both summands in the decomposition are mean zero on the ring. The constants $C,C_0$ are absolute. One may use positive parts or grouped signed endpoints in the first sum as in [§5 of the finite test](finite-flux.md#5-shorter-sums-and-grouping-by-actual-exits).

To deduce (2), apply (1) to the $v$ part of the tail above $Q$, for $s=1,2,4,\ldots$ through $s\le C_2n$, where $C_2$ is a sufficiently large absolute constant. The first interval $[Q,2Q)$ costs $O(\mathcal D(v))$. Stop at the smaller of $Q2^{C_2 n}$ and $2^{k/4}$, adjusting $c_{A'}$ so that the height assumption in (1) holds. Sum the geometric series. For larger inputs use [(3) in the finite test](finite-flux.md#2-uniform-comparison-within-the-cap) with exponent 2. The $u$ part uses the previous linear bound. Finally the mean norm of $g$ costs at most $1+(n-1)\langle|h|\rangle$ by [(8) there](finite-flux.md#5-shorter-sums-and-grouping-by-actual-exits). Apply that test with exponent at least $A'+2$ to absorb its error. This proves (2).

A vanishing upper on a single sequence in (2) would prove [boundedness](../research/late.md). In terms of the specified integral approximation of rank at most $N/16$ one adds its vanishing power error to the norm comparison, with zero denominator and divisible-error exponents. The direct signed test uses the squared norm divided by $XN$.

## 2. The clock stays dispersed after seeing the ternary residue

Use $r$ independent gaps $G_i$ with $\Pr(G_i=b)=2^{-b}$ for $b\ge1$, partial sums $s_i$, clock $p=s_r$ and
$$
 V_r=\sum_{i=1}^r 3^{i-1}2^{-s_i},\qquad b=V_r\bmod3^r.
$$
Let $p_b(t)=\Pr(p=t\mid b)$, setting it to zero where $b$ has no mass. We need
$$
 \mathbb E_b\max_t p_b(t)\ll r^{-1/2}.                            \tag{3}
$$
To check this take $l=\lfloor r/2\rfloor$. By [the entropy argument](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here), the conditional trit deficits $d(j,j)$ are $O_B(j^{-B})$ for every fixed $B$. For $j\le r$ the first $j$ trits of $V_r$ depend only on the first $j$ gaps. Conditioning on $s_r$ rather than $s_j$ adds independent noise to this information, so $d(r,j)\le d(j,j)$. By summing the deficits for $l<j\le r$ and applying Pinsker, one can replace the high $r-l$ trits of $b$ by independent uniforms while preserving the low $l$ trits and $p$, at total variation cost $O_B(r^{-B})$. The left side of (3) is the maximum probability of guessing $p$ from $b$, so it changes by at most that cost.

After replacement, knowing the first $l$ gaps as well can only help the guess. Even then the remaining $r-l$ gaps are independent. The sum of $d$ such gaps has mass $\binom{t-1}{d-1}2^{-t}$ at $t\ge d$, whose maximum is $O(1/\sqrt d)$ by the ratio test and the central binomial bound. This proves (3).

## 3. A contraction for a selected set of clocks

Let $r\ge1$. Suppose every frequency of $h$ with nonzero coefficient has doubling orbit length greater than $4r$. For any subset $J\subseteq\{r,\ldots,4r\}$ define
$$
  B_Jh(y)=3^r\mathbb E\left[
       \mathbf1_{p\in J,\ b\equiv y\bmod3^r}
       h\left(2^p(y-V_r)/3^r\right)\right].
$$
The argument is integral on the indicated event. The function has period $3^r Q$. We claim
$$
      \langle|B_Jh|\rangle\ll r^{-1/4}\mathcal D(h).               \tag{4}
$$
For $y=b+3^r z$ fix $b$ and take the $L^2$ norm in uniform $z\bmod Q$. After dividing by $3^r\Pr(b)$ the operator is a conditional average of $h(2^p z+d)$ with $d=2^p(b-V_r)/3^r\in\mathbb Z$. At frequency $\alpha2^p$ the phase from $d$ has modulus one. Within a doubling orbit $\mathcal O$, write $m_{\mathcal O}=\sum_{\alpha\in\mathcal O}|\widehat h(\alpha)|$. The Fourier coefficients of the conditional average on this orbit have
* sum of absolute values at most $m_{\mathcal O}$, since each clock permutes the orbit and the probabilities used sum to at most one,
* maximum absolute value at most $m_{\mathcal O}\max_t p_b(t)$, since each input frequency reaches any specified output at most once over the allowed clocks.

The sum of squares on this orbit is at most the product of the two bounds. By Parseval the mean absolute value in $z$ is thus at most $\mathcal D(h)\sqrt{\max_t p_b(t)}$. Restoring $3^r\Pr(b)$ and averaging over uniform $b$ weights this bound by the true distribution. Jensen and (3) give (4). The arbitrary choice of $J$ allows for the changing real size of the image as the total clock varies.

## 4. Transport from a finite interval

Take $s$ large, $r=\lfloor s/16\rfloor$, $I=[Q2^s,R)$ with $R\le Q2^{2s}$. Split off all frequencies of conductor at most $12r$. They form a mean-zero trit function of period $3^d$ with $d=O(\log s)$ and mean norm at most $\mathcal D(h)$. Apply [(3) of the finite test](finite-flux.md#2-uniform-comparison-within-the-cap) on the at most $s+2$ octaves of $I$, using exponent 2. This contribution is $O(s^{-1}\mathcal D(h))$. Now keep only the high frequencies, still denoted $h$. Their doubling orbits have length greater than $4r$.

Read $r$ odd steps starting at each odd $x\in I$, with total clock $p$ equal to the sum of the binary valuations $v_2(3x+1)$ at those steps. The event $p>4r$ is determined modulo $2^{4r+1}$ and has exponentially small probability on the odd residues by parity lifting and the geometric tail estimate. By the Chinese remainder theorem it is independent of $x\bmod Q$ on complete periods of length $Q2^{4r+1}$. Counting full periods plus an end fragment on every octave bounds its absolute weighted contribution by
$$
 O\left(s(e^{-c r}+2^{4r-s})\langle|h|\rangle\right)
$$
for an absolute $c>0$. The period bound for the end fragment uses nonnegativity after taking absolute values.

All remaining paths are internal, since every state plus one is at most $(Q2^{2s}+1)(3/2)^{4r}<L$. Reversing the gaps identifies their words with the law in §2, each word having probability $2^{-p}$. In real and integer coordinates the final odd value $y$ satisfies
$$
      y=(3^r/2^p)x+V_r,\qquad
      W_L(x)/x=(3^r/2^p)W_L(y)/y.
$$
For a given word, the condition for the inverse at positive odd $y$ to give an integer is $y\equiv V_r\bmod3^r$. This implies the intermediate divisions are integral by successively stripping the outer powers of three. Each predecessor is then positive odd. Thus the transported interval for $y$ is $(3^r/2^p)I+V_r$ on this one progression, of step $2\cdot3^r$.

Drop $V_r$ at the two real endpoints. As $V_r\le(3/2)^r$, at most two points per word change. The newly included points, if any, still give positive odd inverse integers. After taking the word expectation the error costs at most
$$
 O\left(3^r\frac{Q\langle|h|\rangle}{3^r Q2^{s-4r}}\right)
     =O(2^{4r-s}\langle|h|\rangle).
$$
Here the factor $2^{-p}$ is already in the probability, and $\|h\|_\infty\le Q\langle|h|\rangle$.

It remains to bound the signed sum over positive odd $y$ with multiplier $B_{J(y)}h(y)$, where
$$
 J(y)=\{p:r\le p\le4r,\ y\in (3^r/2^p) I\}.
$$
Partition the support at all interval endpoints. This gives $O(s)$ intervals of constant $J$, each of ratio at most 2. Indeed consecutive left endpoints are dyadic multiples and so are consecutive right endpoints. If the individual images have ratio below 2, skip the empty gaps. Every interval starts above or at $3^r Q2^{s-4r}$. A sum on one such interval in absolute value, using $0\le W_L\le1$, costs $O(\langle |B_J h|\rangle)$ by complete periods of length $3^r Q$, with two possible partial periods. By (4) the result is $O(s r^{-1/4}\mathcal D(h))$. This proves (1), since bounded $s$ are immediate by periods. The proof uses the actual terminal values. No independence of their labels is assumed.

## 5. A second gain from choosing the number of odd steps

One can improve (1) for functions supported on few conductors. Write $h=\sum_{d=1}^n h_d$ by **exact** conductor $3^d$. Thus $h_d$ has period $3^d$ and mean zero on each class modulo $3^{d-1}$. Use normalized counting measure for $\|\cdot\|_2$. Define
$$
 \mathcal M(h)=\sum_d\|h_d\|_2,\qquad
 \mathcal W(h)=\sum_{\alpha\ne0}|\widehat h(\alpha)|.
$$
Under exactly the hypotheses of (1) the same left side is bounded by
$$
       \boxed{\quad O\big(\min\{\sqrt s\,\mathcal M(h),
                                      s^{1/4}\mathcal W(h)\}\big).\quad} \tag{5}
$$
Consequently both $\sqrt n\,\mathcal M(v)$ and $n^{1/4}\mathcal W(v)$ are valid alternatives to $n^{3/4}\mathcal D(v)$ in (2). The infimum may split the function further and use a separate estimate on each piece. In particular, for a single nontrivial character the total tail above the first period costs $O(n^{1/4})$ including at full conductor.

**Proof.** It suffices to take $h=h_d$ of a single exact conductor above $12s$, since smaller conductors are covered directly as in §4. Let $m=\lfloor s/32\rfloor$. In §4 take every integer $r$ from $m$ through $2m$ and average the resulting formulas for the **same** signed sum. The endpoint costs remain negligible. All image intervals, for every $r,p$, now have endpoints of the form $3^r2^{-p}a$ for $a$ one of the two original endpoints. There can be $O(s^2)$ such endpoints. To avoid paying separately for each interval, use complete-period comparison on their common modulus $Q3^{2m}$.

Here are the details of that comparison. The union lies above $Q2^{s-8m}$ and spans at most $O(s)$ octaves. Cut at all endpoints and at all powers of two. On each resulting interval $[Y,Z)$ every $J_r(y)$ is constant. If $M(y)$ denotes the average of the corresponding $B_{J_r}h(y)$ over $r$, then
$$
 \sum_{Y\le y<Z,\ y\ {\rm odd}} |M(y)|/y
      \le\left(\frac{Z-Y}{Y}+\frac{2Q3^{2m}}Y\right)
                  \langle|M|\rangle .
$$
The sum of the relative lengths is $O(s)$ and the sum of the second terms is exponentially small in $s$. This accounts for every change of the clock sets without incurring the number of such changes as a multiplicative penalty.

It remains to estimate $\langle|M|\rangle$ for arbitrary sets $J_r\subseteq[r,4r]$. Use $D_r=B_{J_r}h$ and $\rho_r=3^r\Pr(b=y\bmod3^r)$ as functions of a common uniform $y\bmod Q3^{2m}$. At every fixed bottom word $b$, the calculation of §3 gives
$$
 \mathbb E\left[ |D_r|^2\mid b\right]
   \le \rho_r^2
      \min\big\{\|h\|_2^2,\ \mathcal W(h)^2\max_t p_b(t)\big\}.
                                                                    \tag{6}
$$
The first bound is simply Jensen for the conditional average of affine permutations of $h$. The same reasoning gives $\mathbb E[|D_r|\mid b]\le\rho_r\langle|h|\rangle$.

For exact conductor $3^d$, $D_r$ has conditional mean zero given $y\bmod3^{r+d-1}$. Indeed the last trit of the inverse argument is permuted by every fixed clock with the bottom $r$ trits held fixed. Therefore the $D_r$ occupy distinct levels of the ternary filtration. A complication is that $\rho_r$ need not be bounded. Use the **same reference density** $\rho_m$ for all dates by restricting to
$$
          D_r'=D_r\mathbf1_{\rho_r\le2\rho_m}.
$$
The discarded portion has mean norm at most
$$
 \langle|h|\rangle\,\mathbb E[\rho_r\mathbf1_{\rho_r>2\rho_m}]
      \le 2\langle|h|\rangle\,\mathbb E|\rho_r-\rho_m|
      \ll_B m^{-B}\langle|h|\rangle
$$
for every $B$, by summing [the trit differences (7)](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here). The cutoff depends only on the first $r$ trits, so the conditional mean remains zero. The functions $D_r'/\sqrt{\rho_m}$, set to zero where the divisor vanishes, are pairwise orthogonal. For each $r$,
$$
 \mathbb E \frac{|D_r'|^2}{\rho_m}
   \le 2\min\{\|h\|_2^2,\ O(m^{-1/2})\mathcal W(h)^2\}.
$$
This follows from (6) and (3), since the weight $\rho_r$ converts uniform $b$ to the actual law.

Apply Cauchy–Schwarz with $\mathbb E\rho_m=1$ and then orthogonality. For the average over $m+1$ dates this gives
$$
 \langle|M|\rangle\ll
      \min\{m^{-1/2}\|h\|_2,\ m^{-3/4}\mathcal W(h)\}
$$
including the discarded mass. Multiplication by $O(s)$ and summation over conductors proves (5).

## 6. Blocks of negative residues and individual impulses

Take $h=(Q/M)\mathbf1_I-1$ for any $M$ consecutive residues, for example $I=\{-M,\ldots,-1\}$. The same holds for the image of any such block by an invertible affine map of the trit ring. Then
$$
       \mathcal M(h)\ll\sqrt{Q/M}.                                \tag{7}
$$
Indeed at level $q=3^d\le M$ the count in each class differs from $M/q$ by at most one. Hence the conditional expectation of $h$ has norm at most $q/M$. At $q>M$ each class receives at most one member and the squared norm is $q/M-1$. The norm of $h_d$ cannot exceed the norm of that conditional expectation. Sum the geometric series to get (7). It follows that the tail above $Q$ costs $O(\sqrt{nQ/M})$, which is $o(n)$ if $M/(Q/n)\to\infty$. The selected fraction of residues may tend to zero. For the single-conductor alternative in (5) it suffices more generally to have $\mathcal M(h)=o(\sqrt n)$.

The same argument by averaging positive inverse transfers runs into a sharp obstacle for a single residue. Let $h_a=Q\mathbf1_{\{a\}}-1$ on the ring. For $m\to\infty$ with $2^{10m}/Q\to0$,
$$
 \boxed{\quad
     \left\|\frac1{m+1}\sum_{r=m}^{2m}A^r h_a\right\|_1
                    \longrightarrow 2,\quad}                    \tag{8}
$$
where the norm is the mean absolute value on the common trit period. This is uniform in the representative $a$, including $-1$. In fact any probability average of those dates obeys (8).

For the positive part before subtracting 1, discard words of clock greater than $4r$ at cost $O(e^{-cm})$ in mass. Each remaining word puts its entire contribution on one class
$$
     y\equiv V_r+3^r2^{-p}a\pmod {3^r Q}.
$$
At most $\binom{4r}r\le2^{4r}$ words occur. The union of these classes over the allowed dates has uniform measure at most $O(2^{8m}/Q)$. The subtracted distribution is a convex combination of $\rho_r$, each at most $2^r$ by the geometric inverse formula. Its mass on this union is $O(2^{10m}/Q)$. Both original measures have mass one, so their mean absolute difference tends to 2. This proves (8). It only rules out replacing the actual terminal weights by arbitrary bounded values after short transport. It leaves open cancellation against the specific weights $W_L$.

## 7. Exact checks and scope

[Gap-word code](spectral_penalty.py) · [Exact values](spectral-penalty.json) · [Finite signed formulas and altered-map controls](finite-flux.md#7-checks-and-related-work)

The code checks clocks through $4r$ and the inverse congruences at $1\le r\le5$, including the permutation of the last trit used in §5. At $r=5$, $Q=3^9$, the retained probability is $260595/262144$. The best success mass for predicting the clock from the low five trits on these retained words is $6363/16384$. The mean absolute difference for input $a=-1$ exceeds $1.9791$ even after discarding the long clocks from both sides. These checks test finite formulas, not asymptotics.

Mali's local combined searches used *Collatz thin progression powers three density*, *Collatz trit residue entropy loss exceptional tails*, *Collatz Mazur arithmetic progression short interval*, *Collatz Fourier trit clock conditional* and *Collatz dyadic trit penalty parity progression*. Relevant background includes [mixing with retained clocks](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-3682918bba#n-3682918bba), [a fixed-count Fourier comparison](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-6c8ada1e30#n-6c8ada1e30), [the short interval comparison](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-c9c0295539#n-c9c0295539) and [unit-class density](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?channel=findings&note=n-a09a60dab4#n-a09a60dab4). Their objects and parameter ranges differ. The input used for (3) and (5) is proved in the [elementary trit argument](trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here).

**What remains.** The estimate (5) is useful on a *piece* of the residual. Taking $g$ arbitrary in (2) does not guarantee that $Ag-g$ is smooth or that its positive representatives have small signed mass. In fact the full absolute Fourier sum $\mathcal W(Ag-g)$ is at least $2/\sqrt3$ for mean-one $g$. To see this, at each exact conductor the Fourier update by $A$ takes the preceding conductor, repeats it over the lifts, inserts phases of modulus one, and convolves along doubling by the geometric probabilities. In detail
$$
 \widehat{Ag}(\alpha)=\sum_{b\ge1}
                 2^{-b}\widehat g(3\alpha 2^{-b})
                 e^{-2\pi i\alpha2^{-b}}
$$
with inverse powers computed on the trit ring. Equivalently the output array is the geometric convolution on the doubling orbit of the array $e^{-2\pi i\alpha}\widehat g(3\alpha)$. The inverse of this convolution has absolute column sums at most three, since for the doubling permutation $P$ or its inverse the convolution is $P(2I-P)^{-1}$. Thus on conductor $3^d$, $d\ge2$, the absolute sum after this update is at least the preceding absolute sum. At $d=1$ the update is that of the constant function 1, whose image on the three classes is $(0,1,2)$. Its two nonconstant coefficients have modulus $1/\sqrt3$ each. Summing the reverse triangle inequality over all levels, with $\widehat g$ zero at the final level, gives the lower bound $2/\sqrt3$. This already prevents the pure $\mathcal W$ penalty from tending to zero. A mixed trial or better control of the signed representatives is necessary.
