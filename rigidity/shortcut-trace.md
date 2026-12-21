# A single dyadic conductor at a fixed shortcut clock

**Paper result on boundedness.** At row $n$ the input is an explicit trit density, advanced by exactly $n$ shortcut steps. A single test may use a separate clock $H$. All its binary Fourier frequencies have exact denominator $2^{H+1}$. The lower bounds below persist for $H$ growing linearly, and in an averaged form even for polynomial clocks. A strict enough signed upper estimate remains open.

[Exact code](checks/shortcut_trace.py) · [Data](evidence/shortcut_trace.json) · [Handoff](handoffs/shortcut-trace.json) · [Odd-step companion](primitive-trace.md)

## 1. The test

Let $T$ be the positive shortcut, $\chi(y)=(-1)^{y+1}$, $\gamma=\log_2 3$, $q=2/\gamma-1$. Use **all** integers in
$$
 r_0(y)=1,\qquad r_{n+1}(y)=\frac12 r_n(2y)+
 \frac32\mathbf1_{y\equiv2\bmod3}r_n((2y-1)/3).
 \tag{1}
$$
Omit the second term unless its argument is integral. The row has period $3^n$ and mean one. Define $m=\lfloor\sqrt n\rfloor$ and
$$
 Z_{n,H}=\frac1n\sum_{1\le y\le3^n}
       \frac{r_n(y)-r_m(y)}y\,\chi(T^H y).
 \tag{2}
$$
The sign flips upon adding $2^H$ to $y$ since the first $H$ parities agree and the outputs differ by an odd power of three, allowing the power $3^0$. Hence its Fourier support on $\mathbb Z/2^{H+1}\mathbb Z$ uses only odd numerators. In particular the zero and half-frequency coefficients vanish for $H\ge1$. This statement does not exclude individual frequencies close to either one.

Let $\delta=c-K$ be the [harmonic defect](../inverse/harmonic-trace.md#3-the-variation-and-the-exact-missing-mass), $c=\frac12\ln(4/3)$. The paper conclusions are as follows.

* If $H_n/n\to\kappa\ge0$, then
$$
 \liminf_n Z_{n,H_n}\ \ge\big(q-(1-q)\kappa\big)\delta .
 \tag{3}
$$
This is strictly positive in the presence of a single unbounded trajectory if $\kappa<q/(1-q)$, approximately $0.3548$.
* For **any** fixed $\kappa\ge0$ and $H_n=\lfloor\kappa n\rfloor$,
$$
 \liminf_{\substack{N\to\infty\\M/N\to\infty}}
 \frac{1}{\log(M/N)}\sum_{n=N}^M\frac{Z_{n,H_n}}n\ \ge q\delta .
 \tag{4}
$$
* If $D/n\to\infty$ and $C>1/q$ is fixed, then
$$
 \liminf_n\frac{1}{\lfloor CD\rfloor-D}
        \sum_{D\le H<\lfloor CD\rfloor}Z_{n,H}
 \ \ge\ \frac{qC-1}{C-1}\delta .                       \tag{5}
$$
One can take $C=4$. All logarithms in (4) use base $e$.

Consequently an **upper** of $o(1)$ along even one indicated sequence in a positive-coefficient case proves `noDivergentOrbit`, via $\delta=0$, [the cap inequality](../inverse/harmonic-trace.md#4-upper-estimate-on-the-true-cap-error) and [the formal late criterion](../lean/ATG/LateStay.lean). Only this last implication is invoked as Lean-checked. In §4 there is also a direct proof of strict positivity from a single escaping component.

## 2. The trit comparison at fixed binary time

The transfer in (1) pushes a trit law forward by choosing $z\mapsto z/2$ or $z\mapsto(3z+1)/2$ with equal probability on $\mathbb Z_3$. The factors are the densities of the two images of normalized Haar measure times $1/2$. In particular $r_n$ is a probability density and $\|r_n\|_\infty\le2^n$. We will need
$$
 Q_j^{-1}\sum_{y=1}^{Q_j}|r_{j+1}(y)-r_j(y)|
 \ll_A(1+j)^{-A},\qquad Q_j=3^{j+1}.                  \tag{6}
$$
The random bits in this comparison are independent. No assertion of random parity on an individual trajectory is used.

Apply the same $j$ random maps to initial trit laws with densities $r_1$ and 1. Read the maps from outside to inside. Given $s$ odd maps at positions $p_1<\cdots<p_s$ the output from $z$ is
$$
 V_s+3^s 2^{-j}z,\qquad V_s=\sum_{i=1}^s 3^{i-1}2^{-p_i}.
$$
Because $r_1$ depends only on the first trit, in each case all trits above position $s+1$ are uniform after conditioning on the word and the first trit of $z$. For fixed $s\ge1$ and $p_s=p$ the word masses on $V_s$ are the joint geometric gap law at this clock, multiplied by $2^{-(j-p)}$. Indeed the latter factor pays for the trailing even maps. Replace the $(s+1)$st trit of $V_s$ by a fresh uniform trit keeping the clock. Its translation by $3^s2^{-j}z$ then has the same law for either input. The total replacement error at fixed $s$, summed over $p\le j$, is $O_A(s^{-A})$ by [the joint estimate, (1) at $h=1$](../atg/tao-clock.md#1-estimate), derived from [Tao, Lemma 7.2 and (7.10)](https://arxiv.org/pdf/1909.03562v7#page=34). The multiplier is at most one. Sum over $s\ge j/4$ with an increased exponent. The complementary binomial tail is exponentially small. This gives (6).

## 3. Ordinary positive transport

On positive integers put
$$
 w(x)=
 \begin{cases} 3x/(3x+1),&x\text{ odd},\\1,&x\text{ even},\end{cases}
\quad W_i(x)=\prod_{t<i}w(T^t x),\quad
 Fv=\sum_x w(x)v(x)\delta_{Tx}.
$$
Here $\delta_z$ denotes a point mass. With $a_i(y)=r_i(y)/y$ one has $a_{i+1}=Fa_i$ exactly. This uses both ordinary positive predecessors, $2y$ and, when integral, $(2y-1)/3$. Let
$$
 D_i=a_{i+1}-a_i,\quad d_i=D_i\mathbf1_{y\le Q_i},\quad
 t_i=D_i-d_i,\quad u_0=d_0,\quad
 u_{i+1}=\mathbf1_{y\le Q_{i+1}}F t_i .
$$
Adapting the one-period cut in [n-1ec045a3e0, (4)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1ec045a3e0), we obtain
$$
 d_i=\sum_{0\le j\le i}F^{i-j}u_j,\qquad
 \sum_{j,x}(1+j+\log x)^A |u_j(x)|<\infty .
 \tag{7}
$$
Indeed $Tx\le2x$ prevents loss from the cut part. Since $Tx\ge x/2$, only $Q_i<x\le6Q_i$ from $t_i$ can enter the next cut. Its absolute mass saves arbitrary powers by (6). Every $u_j$ is supported below or at $Q_j$.

The test uses the row **difference** in (2). The entire contribution of the tails $t_i$ for $m\le i<n$, through $3^n$, costs at most
$$
 C_A (1+n)\sum_{i=m}^{n-1}(1+i)^{-A} .
$$
This follows by covering the interval above $Q_i$ by $O(n)$ octaves and using (6) on each. In particular the error saves arbitrary powers of $n$, **uniformly for every bounded test of modulus at most one**, without a restriction on its period. By (7) the contribution of $d_i$ for $i<m$ costs $O(m)$ in absolute mass. With $\chi_H(y)=\chi(T^H y)$ it follows that
$$
 Z_{n,H}
 =\frac1n\sum_{j,x} u_j(x)
       \sum_{0\le i<n-j} W_i(x)\chi_H(T^i x)+o(1).
 \tag{8}
$$
This is valid for **all integers $H\ge0$**, including choices growing faster than any polynomial.

## 4. The limiting charges

Let $W_\infty=\lim W_i$. On every bounded orbit this limit is zero, since the eventual cycle includes an odd vertex. On any escaping orbit it is positive by the [reciprocal packing bound](../inverse/trace-rank.md#2-reciprocal-summability-for-an-individual-path). Replacing $W_i$ by $W_\infty$ in (8) costs $o(1)$ uniformly in $H$. For each fixed source this follows by Cesàro averaging, and (7) dominates all the errors. Group escaping paths by eventual meeting up to arbitrary time shifts, choosing one ray $T^i b_C$ in each class $C$. Define
$$
 \delta_C^*=\sum_{j,\ x\in C}u_j(x)W_\infty(x),\qquad
 \delta^*=\sum_C\delta_C^* .
$$
For every $C$ these charges are nonnegative. To see this set $h_C(x)=r-l$ if $T^l x=T^r b_C$, well defined since the ray does not repeat. For any fixed integer $k$, telescope $a_n$ at $y=T^{n+k}b_C$. The initial $1/y$ tends to zero and the tails $t_i$ contribute $o(1)$, since each fixed tail vanishes at infinity and $\|t_i\|_\infty\le 2^{i+1}/Q_i$. Each source from $C$ eventually visits the moving target at the date $j+n+k-h_C(x)$, exactly once. Dominated convergence using (7) gives
$$
 0\le \lim_n a_n(T^{n+k}b_C)=
 \sum_{\substack{j,\ x\in C\\ h_C(x)-j\ge k+1}}u_j(x)W_\infty(x).
 \tag{9}
$$
Let $k\to-\infty$ to prove the sign.

For fixed $x\in C$ the average of $\chi_H$ over its first $n-j$ iterates differs from the corresponding normalized sum on the chosen ray up to $n$ by $O_{j,x}(1/n)$. Indeed after a fixed date the two lists agree up to a fixed shift, uniformly in $H$. Summable domination now proves
$$
 \boxed{\quad Z_{n,H}=\sum_C\delta_C^*
       \frac1n\sum_{H\le t<H+n}\chi(T^t b_C)+o(1)
       \quad\text{uniformly for all }H\ge0 .\quad}       \tag{10}
$$

For strict positivity alone one can bypass the identification with $\delta$ in §5. If there is an escape, choose the [sheltered anchor](../research/exit-block.md#2-what-the-positive-predecessor-argument-has-to-supply) for $b_C$. At every sufficiently large multiple $v$ of 40 at least $\epsilon2^v$ starts $x\le2^v$ reach it by $26v$ steps. Discard $x<\epsilon2^v/2$. For this ray the left limit in (9) is at least the sum of $W_\infty(x)/x$ over any finite set of starts with $h_C(x)=k$. This follows from $a_n=F^n a_0$ and positivity. Take separated multiples of 40 so the retained intervals are disjoint. Each selected interval contributes a fixed positive amount to the sum of (9) over $-26v\le k\le0$, using the uniform positive lower bound on $W_\infty$ for escapes. Through scale $v$ there are $\gg v$ such intervals. The limits in (9) therefore cannot tend to zero as $k\to-\infty$, so $\delta_C^*>0$.

## 5. Why the charge is precisely the harmonic defect

Set
$$
 J_i=\sum_{y\ge1}\frac{r_i(y)-1}{y},\qquad
 K_i^*=\sum_{y\ {\rm odd}}\frac{r_i(y)}{y(3y+1)} .
$$
The first series converges by periodicity and mean zero of its numerator. We have
$$
 J_{i+1}-J_i=c-K_i^*,\qquad
 \lim_i (J_{i+1}-J_i)=\delta^* .                        \tag{11}
$$
For the first identity apply $a_{i+1}=Fa_i$ with cutoff $y\le B$. From $x\le B$ the loss is $1-w(x)$ in addition to the boundary terms. More precisely the difference is the negative loss over $x\le B$, plus the contribution of even $B<x\le2B$ and minus the discounted contribution of odd $(2B-1)/3<x\le B$. Periodicity with odd period gives limiting boundary terms $\frac12\ln2$ and $-\frac12\ln(3/2)$ for each fixed $i$. For the second identity, the tail of $\sum D_i$ above $Q_i$ costs $O_A((1+i)^{-A})$ by subtracting the left endpoint reciprocal on each period and applying (6). The cut part converges in total signed mass by (7) and $W_i\to W_\infty$.

To compare $K_i^*$ with the odd-step limiting trace use the same argument as [the integrated harmonic balance](../inverse/harmonic-trace.md#3-the-variation-and-the-exact-missing-mass), keeping time in shortcut steps. Here are the changes explicitly. Put
$$
 R_i(x)=W_i(x)(1-w(T^i x)),\quad
 P_i(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}R_i(x),\quad P_{-1}=0 .
$$
Then $\sum_i R_i(x)=1-W_\infty(x)$ and $\int_{\mathbb R}P_i(v)\,dv=K_i^*/\ln2$, by summing over all positive $x$. With $b=\gamma-1$,
$$
 E_i(v)=P_i(v)-\tfrac12P_{i-1}(v-1)-\tfrac12P_{i-1}(v+b)
 \quad\text{satisfies}\quad
 \sum_{i\ge0}|E_i(v)|\ll_A v^{-A}
 \tag{12}
$$
at large $v$. Split by parity. The loss at date zero and the cost of replacing $w(x)$ by 1 on later rewards are $O(2^{-v})$ together. Compare the odd images $3z+2$ to the whole interval by [the matched-progression argument](local-transport.md#2-a-uniform-local-mean-identity) with its exact clock. On matched paths the two starting points reach the same positive integer at the same shortcut date by time $v/2$. The earlier losses and the deviation of the incoming discounts from one cost $O(v2^{-v/2})$ per path. The unmatched part costs $O_A(v^{-A})$ by the total reward bound and the quoted coupling, and rounding costs $O(2^{-v})$. This proves (12) with one error budget over all dates.

For $Q_i'(V)=\int_V^\infty P_i(v)\,dv$ the integrated relation is
$$
 Q_i'(V)-Q_{i-1}'(V)
 =\tfrac12\int_{V-1}^V P_{i-1}(v)\,dv
 -\tfrac12\int_V^{V+b}P_{i-1}(v)\,dv+\int_V^\infty E_i(v)\,dv.
$$
At fixed $V$ the part below $V$ vanishes as $i\to\infty$ since the starts are bounded and each has summable rewards. Sum in $i$, use (11), and set $H(v)=2^{-v}\sum_{2^v\le x<2^{v+1}}W_\infty(x)$. This gives
$$
 \frac{c-\delta^*}{\ln2}
 =\frac{1-b}2-\frac12\int_{V-1}^V H(v)\,dv
          +\frac12\int_V^{V+b}H(v)\,dv+O_A(V^{1-A}).
$$
Averaging over $V\in[U,2U]$ yields $\delta^*=c\lim_{U\to\infty}U^{-1}\int_U^{2U}H(v)\,dv=\delta$, by (9) of the harmonic trace. The product $W_\infty$ is the same at both clocks because halving contributes factor one.

## 6. The two endpoints of a moved test

For a fixed escaping $x$ let $A_x(t)=\sum_{0\le j<t}\chi(T^j x)$. By telescoping $\log_2 T^t x$ we have
$$
 A_x(t)\ge qt-o_x(t).
 \tag{13}
$$
Indeed if there are $p$ odd departures then $\log_2 T^t x=\log_2 x+\gamma p-t+o_x(t)$ because the states tend to infinity. Use $T^t x\ge1$. The elementary bound $|A_x(t)|\le t$ is uniform.

For (3) the lost initial interval contributes at most $H_n$, while the longer interval contributes at least $q(H_n+n)-o_x(n)$. Apply (10) and bounded convergence, or Fatou after adding a constant.

For (4) interchange the sum of shortcut signs with the weighted date sums for one fixed $x$. For $t$ away from the two ends the total coefficient of $\chi(T^t x)$ is
$$
 \sum_{\substack{n\ge1\\\lfloor\kappa n\rfloor\le t<\lfloor\kappa n\rfloor+n}}
       \frac1{n^2}=\frac1t+O_\kappa(t^{-2}).
$$
Indeed the allowed interval runs from $(t+1)/(\kappa+1)$ up to $(t+1)/\kappa$, with the upper endpoint omitted and infinite when $\kappa=0$. Restricting $n$ to $[N,M]$ changes the sum of signs with these coefficients from $\sum_{t=N}^M\chi(T^t x)/t$ by $O_\kappa(1)$. For $\kappa>0$ the endpoints affect bounded-ratio intervals around $N$ and $M$. For $\kappa=0$ the omitted tail costs $O(1/M)$ per $t\le M$ and the initial $t<N$ cost $O(1)$ together. Partial summation with (13) now gives (4).

For (5) the normalized average of intervals of length $n$ differs from the average of the signs on $[D,\lfloor CD\rfloor)$ by $O_C(n/D)$ by counting the two boundaries. Apply (13) at the upper endpoint and $A_x(D)\le D$ at the lower one. By the uniformity in (10), **no polynomial upper restriction on $D$ is actually needed**.

## 7. A direct upper on the far range and a resonance obstruction

There is an elementary reduction of the length of the first-period test. For any $\epsilon>0$, omitting everything above $(3/2)^n 2^{n^\epsilon}$ in (2) costs $O_{A,\epsilon}(n^{-A})$, uniformly in $H$. To check this, use the decomposition before (8), keeping $i\ge m$. All tail terms save arbitrary powers. A source $u_j$ is supported on $x\le 3^{j+1}$ and $T^t x+1\le(3/2)^t(x+1)$. The part at date $i$ from $j\le n^\epsilon/2$ therefore lies below the cutoff for sufficiently large $n$. The other sources save arbitrary powers by (7).

A pure-conductor condition alone is too weak above this scale. In fact the proof of (10) works **in total variation**, replacing $\chi_H$ by any function of absolute value at most 1, with the same uniform error. Thus the measure
$$
 \frac1n\sum_{y\le3^n}\frac{r_n(y)-r_m(y)}y\,\delta_y
$$
has norm tending to $\delta$ and negative mass tending to zero. If $H\ge(\gamma-1+\epsilon)n$, use the pure sign $+1$ on $0\le y<2^H$, extended by the opposite sign on $[2^H,2^{H+1})$ and periodically. Its test tends to $\delta$ just by the far-range upper. This sign has the same conductor constraint but encodes none of the parity itinerary. Therefore gaining cancellation requires the specific coefficients or a bound already strong enough to prove $\delta=0$.

In particular an unrestricted Cauchy–Schwarz estimate over that full dyadic period can charge $2^H$ entries even though the mass comes from much smaller positive representatives. The strongest remaining upper sought here is a signed one for those representatives, using the actual sign in (2). The clock comparison (6) bounds full ternary means only.

## 8. Checks and controls

Run `python rigidity/checks/shortcut_trace.py --check`. The [integer verifier](checks/shortcut_trace.py) reconstructs (1) by direct enumeration of all binary words through $n=7$, compares six signed source steps to the full positive predecessor sum, and checks the sign flip for every residue through $H=12$. The [data](evidence/shortcut_trace.json) use integer outward rounding. At $n=9$ they give
$$
 .04821<Z_{9,0}<.04822,\qquad
 -.00589<Z_{9,3}<-.00588,\qquad
 .01383<Z_{9,9}<.01384 .
$$
Thus one cannot assume all finite signs are nonpositive or invariant under shifting. For $3x-1$ the odd fixed state 1 has weight $3/2$. For $3x+5$ a trit branch uses the negative predecessor $-1$ at target 1. A planted change at 5 removes the actual edge $5\mapsto8$ while the arithmetic row (1) retains it. These are failures of discounting or exact transport before the estimate on the intermediate positive representatives is attempted.

## 9. A convexity test that fails

A possible direct bound was to majorize $r_n$ by the uniform density against decreasing convex test functions on the positive integers. Define
$$
 B_n(t)=\sum_{1\le y\le t}(t+1-y)(r_n(y)-1).
$$
An upper $B_n(t)\le C t^{2-\epsilon}$ with fixed $\epsilon>0$ for all $n,t$ would bound $J_n$ uniformly. Indeed $1/y=\sum_{t\ge y}2(t+1-y)/(t(t+1)(t+2))$. Apply this to the signed difference by twice summing by parts. The remainder vanishes at each fixed $n$ because the periodic signed row has bounded partial sums and $B_n(t)=O_n(t)$. By (11), $J_n/n\to\delta$, so this upper would suffice.

The simple sign $B_n(t)\le0$ even beyond the smallest inputs is false. Exact integer recursion at $n=13$ gives
$$
 B_{13}(672)=-4905/512,\qquad
 B_{13}(673)=28615/4096,\qquad
 B_{13}(5639)=573915609/8192 .
$$
The [verifier](checks/shortcut_trace.py) computes these using only the initial segments needed at the preceding rows. The power saving is unproved.
