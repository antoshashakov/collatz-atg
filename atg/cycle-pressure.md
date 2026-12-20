# A weighted excursion bound for a single orbit

**Status.** Paper theorem with [exact finite certificates](cycle-pressure.json) and a [standalone verifier](cycle_pressure.py). The counting argument needs no ATG assumption. The cycle application uses one clearly separated period input. This is a constraint on every sufficiently high counterexample meeting the hypotheses. It leaves sparse returns and low minima open. No claim of priority or Lean verification.

## Result

Use the shortcut $T(2u)=u,\ T(2u+1)=3u+2$. Count **all** departures, including even ones. Suppose $X\to\infty$ and $x_0,\ldots,x_{M-1}\ge X$ are distinct consecutive states with $M\ge X^{\alpha-o(1)}$. In particular, the states of one least period of a cycle qualify if the period has this lower bound. For every row with a number in the relevant column, the fraction of departures strictly above $RX$ eventually exceeds that number.

| $R$ | $\alpha=1/2$ | $\alpha=1/3$ |
| ---: | ---: | ---: |
| 3 | 19.4% | 9.6% |
| 3.5 | 12.9% | 4.6% |
| 4 | 7.49% | 1.25% |
| 4.15 | **6.23%** | **0.56%** |
| 4.5 | 3.55% | |
| 5 | 1.65% | |
| 5.5 | 0.38% | |
| 5.75 | 0.0031% | |

A second application of the same argument gives

$$
\frac1M\sum_{i=0}^{M-1}\frac{X}{x_i}<
\begin{cases}
0.5096&\alpha=1/2,\\
0.559&\alpha=1/3.
\end{cases}
\tag{1}
$$

The estimates apply to a selected path, even when all other starts in its size range behave differently. For an escaping trajectory, one may for instance take a segment after its last visit below $X$. The result allows the entire segment to lie far above $X$.

### Period inputs for primitive cycles

Take $X$ to be the minimum, $P$ the shortcut period, $k$ the number of odd departures and $a=\log_2 3$. The product around the cycle gives

$$
0<\Lambda=P\ln 2-k\ln3
=\sum_{x_i\ {\rm odd}}\ln(1+1/(3x_i))<k/(3X).
\tag{2}
$$

Thus $P/k\to a$ and $k\to\infty$. Either input below suffices for its respective column.

* The [OpenAI family 382 source declaration](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L14-L65), listed in the [formalization map](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/formalization.yaml#L1384-L1386), gives irrationality exponent two for irrational real curve periods. We use this as an **external input**. The field contains $\ln d=\int_1^d dz/z$ on the smooth affine curve $\mathbb G_m$ for $d=2,3$, with algebraic endpoints, hence also $a$. Unique factorization makes $a$ irrational. Thus for each $\epsilon>0$ and all large $k$, $\Lambda\ge(\ln2)k^{-1-\epsilon}$. Combining with (2) gives $P\ge X^{1/2-o(1)}$. This application of the period exponent is already in [Hart, n-0761b91ac5](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0761b91ac5). We have not built or independently verified the upstream Lean development.
* [Chudnovsky, Corollary 1.2](https://arxiv.org/html/2611.30820v1#S1.SS1) applied to 2 and 3 gives $\Lambda\gg_\epsilon P^{-2-\epsilon}$. The logarithms have no integer relation. This weaker external preprint input gives $P\ge X^{1/3-o(1)}$.

On the cycle put $A=\sum_i X/x_i$, $B=\sum_{x_i\ {\rm odd}} X/x_i$. Shifting the whole sum by one date gives $A\le2(A-B)+(2/3)B$, so $B\le 3A/4$. Thus $\Lambda<B/(3X)\le A/(4X)$. With (1) the cycle must satisfy

$$
\boxed{\ \Lambda<0.1274\,P/X\quad(\alpha=1/2),\qquad
\Lambda<0.13975\,P/X\quad(\alpha=1/3).\ }
\tag{3}
$$

The first bound follows from $0.5096/4$, the second from $0.559/4$. This couples the occupation estimate to the actual arithmetic gap. For $P/k=p/q$ in lowest terms it bounds $X$ by $0.1274\,p/(p\ln 2-q\ln3)$ in the first case, independently of the common factor. The onset is ineffective.

## Proof of the path theorem

### 1. Put the accumulated error on the safe side

Set $\gamma=\log_3 2$, $e_i=x_i\bmod 2$, $J_t=\sum_{i<t}e_i$. For a window of $n$ steps with all $n+1$ states at least $X$,

$$
y_t=\log_3(x_t/X)=y_0+J_t-\gamma t+\delta_t,\qquad
0\le\delta_t\le \frac{n}{3X\ln 3}.
$$

For the excursion test choose $C=R$. For the reciprocal test take $C=3$. In both cases put $n=\lceil\log_2(CX+1)\rceil$ and first count window starts $X\le x_0\le CX$. Define

$$
y'_t=y_0+n/X+J_t-\gamma t,\qquad
k_t=\lfloor y'_t\rfloor,\qquad z_t=3^{y'_t-k_t}\in[1,3).
$$

Then $k_t\ge0$, $y_t\le y'_t\le y_t+n/X$. Up to this point no bound on excursions is used. The ideal dynamics is exactly

$$
d_t=\mathbf1_{z_t<2},\qquad z_{t+1}=3^{d_t}z_t/2,\qquad
k_{t+1}=k_t+e_t-d_t.
\tag{4}
$$

A zero initial layer at $z_t<2$ forces $e_t=1$. The phase $\log_3 z_t$ rotates by $-\gamma$ irrespective of the bits. Inflating $R$ to $R'=R+10^{-6}$ absorbs the error for every sufficiently large $X$. Each ideal departure with $3^{k_t}z_t>R'$ has $x_t>RX$. Also $(3^{k_t}z_t)^{-1}\ge 3^{-n/X} X/x_t$.

### 2. Bound a weighted count without charging every possible starting phase

Assign positive weights $w(z,k)$ bounded above and below, piecewise constant in $z$ on a common finite partition, with a constant tail for large $k$. For each $z$ let $d=\mathbf1_{z<2}$, $R_0z=3^d z/2$, and define the positive operator

$$
(B_z v)(k)=w(z,k)\sum_{\substack{e=0,1\\k+e-d\ge0}}v(k+e-d).
$$

For a fixed integer $L\ge1$ set $v_z=B_z B_{R_0 z}\cdots B_{R_0^{L-1}z}\mathbf1$. This vector is bounded above and bounded away from zero uniformly in $z,k$ since the choice $e=d$ is always legal. Let

$$
r(z)=\max_{k\ge0}\frac{(B_z v_{R_0z})(k)}{v_z(k)},\qquad
F=\int_1^3\log_2 r(z)\,\frac{dz}{z\ln 3}.
\tag{5}
$$

Only finitely many $k$ matter. A vector constant from level $K$ onward has the same property after one update from level $\max(K+d,K_w)$, where $K_w$ starts the weight tail. By positivity, iteration of $B_z v_{R_0 z}\le r(z)v_z$ bounds the total weight of all legal length-$n$ bit words for fixed initial $k,z$ by $O_L(1)\prod_{t<n}r(R_0^tz)$.

The logarithm of the product is $nF+o(n)$ **uniformly** in the initial phase. Indeed for each nonzero Fourier mode on the circle the normalized geometric sum is uniformly $O(1/n)$ because $\gamma$ is irrational. Approximate continuous functions by trigonometric polynomials. Squeeze the finite step function between continuous upper and lower bounds with arbitrarily small integral gap, including the assigned values at endpoints. This proves the uniform assertion.

The initial layer has $O_C(1)$ choices. For all length-$n$ words together, the union of the preimages of all weight and shift discontinuities under the first $n$ rotations cuts the circle into $O(n)$ cells, counting endpoints separately. Within each cell every word has the same legal status and weight. The shortcut parity bits distinguish starts modulo $2^n$. Indeed starts with a common $t$-prefix differ at date $t$ by $3^{J_t}(x_0-x'_0)/2^t$, so matching the next parity gives one more factor of two in the initial difference. Since $CX<2^n$, each bit word represents at most one integer in the interval. Hence the weighted count over **actual eligible starts** is at most

$$
2^{nF+o(n)}.
\tag{6}
$$

The phase partition costs only a polynomial factor. Relaxing the requirement that the next phase be the prescribed rotation at every step would lose this fact.

### 3. Use the two weights and tile the entire orbit

For excursions put $w(z,k)=D^{-\mathbf1_{3^kz>R'}}$ with $D>1$. Any window with at most $\eta n$ actual high departures has weight at least $D^{-\eta n}$. The verifier supplies $F+\eta\log_2 D<\alpha$ for each table entry. By strictness choose $\eta'>\eta$ still satisfying this inequality. By (6), at most $O(X^{\alpha-\epsilon})$ integer starts in the interval can have at most $\eta'n$ high departures, for some fixed $\epsilon>0$.

For (1) choose $\beta=3$ for $\alpha=1/2$, $\beta=4$ for $\alpha=1/3$, and

$$
j=\left\lceil\frac{256}{3^k z}\right\rceil,\qquad
w(z,k)=\frac{\left\lceil 2^{16}\,2^{\beta j/256}\right\rceil}{2^{16}}
\ \ge\ 2^{\beta/(3^k z)}.
$$

Here $F-\beta c<\alpha$ for the specified constant $c$. Choose $1/3<c'<c$ still satisfying the inequality. A window with mean $X/x_t$ at least $c'$ has weight at least $2^{\beta 3^{-n/X}c'n}$. Again at most $O(X^{\alpha-\epsilon})$ starts can violate the stronger window conclusion.

Now read the distinct path in order. At a start at most $CX$, take a complete length-$n$ window and advance by $n$. At a larger start take a single departure. Stop if fewer than $n+1$ states remain. The exceptional windows cover $O(nX^{\alpha-\epsilon})=o(M)$ departures by distinctness. The unprocessed tail has size at most $n$. Every singleton is high in the first test and contributes less than $1/3$ in the second. The nonexceptional windows satisfy the stricter bounds. Averaging proves both assertions. This tiling avoids dividing the allowed error by the fraction of low starts. ∎

## Replaying the finite inequalities

From the repository root run the two commands with Python 3.10 or newer. The first recomputes the full table and checks it. The second displays the JSON.

~~~sh
python atg/cycle_pressure.py
python atg/cycle_pressure.py --print
~~~

The [certificate](cycle-pressure.json) stores each rational input, the lookahead $L$, the number of open phase cells, an upward rounded bound for $2^{32}F$, the exact comparison target and a SHA-256 checksum over the computed cell endpoints and local quotients. The checksums help compare runs. The proof uses the arithmetic inequalities.

* For the band tests the phase markers are $1,2$ and the normalization of $R'$ into $[1,3)$ by powers of 3. For reciprocals add the normalizations of $256/j$, $1\le j\le256$. Take the union of their first $L+1$ inverse images under (4), including the zeroth. Every interior is constant for the required instructions. Endpoints have zero integral. The uniform averaging proof above handles their bounded values on actual trajectories.
* The positive vector is computed backwards with an exact integer scaling at each step. If $d=0$ use neighboring sums. If $d=1$ prepend the old first entry to these sums since the move below zero is forbidden. Multiply by the integer weight numerator. A tail entry repeats forever. The quotient in (5) compares lengths $L+1$ and $L$ at the **same** starting phase, dividing out one factor of the common denominator. Separate exhaustive enumeration through six dates checks the update rule on both weight designs with a smaller grid for the reciprocal test.
* Every power ceiling is determined by comparing integer powers. For $1\le u\le3$, use $v=(u-1)/(u+1)\le1/2$ and $2\sum_{i=1,3,\ldots,31} v^i/i$ for $\ln u$. After scaling by $2^{32}$, downward rounding each term costs at most 16 units and the remaining tail costs at most $2^{33}(1/2)^{33}/(33(1-1/4))<1$. Normalize other logarithms first. Multiply signed interval endpoints and sum the upper bounds. For example $R=4.15$, $L=16$, $D=4$ gives $F\le1612132059/2^{32}$. Adding $2(0.0623)$ still gives strictly less than $1/2$.

## Relation to earlier results and the remaining implication

The starting comparison is the period mechanism of [Hart](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0761b91ac5), itself an application of an external result in the ATG family. In the Collatz step, a finite positive supersolution prices a branching path. The argument does not invoke a tensor-rank theorem. Related approaches have different strengths.

* [Strip packing, n-ab8db2f98d](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-ab8db2f98d) uses odd-state bands, backward 3-adic separation and finite supersolutions. Forward shortcut separation permits (4) with the phase known independently of the next symbol. Soft penalties count actual excursion dates even on paths with very many short visits.
* [n-1f8016899d](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-1f8016899d) analyzes the information distribution if 99.5% of a primitive cycle stays below $4.15X$. The 0.56% row rules out that premise asymptotically already with the weaker period input. Its independent hypotheses and methods matter.
* [n-683328858e](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-683328858e) covers full confinement for every fixed ratio below 6 with the weaker period input. [Hart's fourth-moment method](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-860eb42bee), with the stronger period input, reaches 7.69 with a much smaller positive excursion fraction. The results above concern **quantitative occupation and the reciprocal mean** at smaller radii.

A precise remaining arithmetic target follows from (3). Fix a certified lower verification threshold $X_0$ and an effective onset for an appropriate form of (3). For every binary word of length $P$ with $k>0$ ones, write $2^PT^P x=3^kx+B$ on its residue class. Rotate a putative cycle to its minimum. It suffices to show for every primitive word with $D=2^P-3^k>0$ and $D\mid B$ that the integral root $X=B/D>X_0$, realizing that word and minimum, must satisfy $\Lambda\ge0.1274P/X$ or violate one of the strict excursion bounds. That would contradict the large-cycle theorem under the first period input. A separate proof over all remaining minima would finish **noNontrivialCycle**. The target is open and this is only a conditional reduction. In particular no effective onset is supplied by the external period theorem.

The test cannot exclude every orbit solely by adjusting the weight on heights. For a concrete obstruction take long ideal words in (4) starting with $k_0=n+2$. Both moves are legal throughout and all dates are above any fixed band for that length if $k_0$ is further increased by a fixed amount. A selected positive orbit requires integrality and a return mechanism. Even restricting to ideal paths with **bounded** layers does not resolve this problem, as the following sharper test shows.

### Why unrestricted layer entropy exceeds one half

Cut the ideal rotation into consecutive blocks of length $b$. At every block boundary prescribe layer $b$. In a block let $s=\sum d_t$. Every word of weight $s$ returns the layer to $b$ and never leaves $[0,2b]$. The rotation gives $s\in\{\lfloor b\gamma\rfloor,\lceil b\gamma\rceil\}$. Thus for any starting phase and $N$ blocks, the number of such legal words is at least

$$
\left(\min_{s=\lfloor b\gamma\rfloor,\lceil b\gamma\rceil}
\binom bs\right)^N.
$$

The growth in bits per step tends to $H_2(\gamma)>1/2$ as $b$ increases. These are paths of the ideal model. They do not certify cycles of positive integers. This shows why a purely symbolic upper bound below the period exponent, uniform over all fixed bands, fails. A productive next test is to track equalities of integer numerators or ternary carries in addition to the rotation, as in the fourth-moment argument above.
