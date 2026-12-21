# Finite exit averages in general odd progressions

**Paper estimate for actual labels.** We need transfer at a modulus prime to 6 in the [negative lift construction](negative-lifts.md). The trit multiplier arguments do not immediately give this. Here a stationary chain moves the tests at different trit depths to the **same** terminal observable. Averaging then gives a square-root saving in the number of available trits. The price depends on the modulus away from 3.

[Arithmetic replay](checks/negative_lifts.py) · [Values](evidence/negative_lifts.json) · [Handoff](handoffs/odd-ap.json)

## 1. The estimate

Use the [finite first-exit weights](../atg/finite-flux.md#1-statement) $W_L$, for the shortcut $T(2x)=x$, $T(2x+1)=3x+2$. Write $X=2^k$, $L\ge3X$, $U=(\ln X)/4$, $V=(\ln X)/2$, $I=[e^U,e^V)$. Put
$$
 {\cal O}(f)=\frac2{V-U}\sum_{x\in I,\ x\ {\rm odd}}\frac{W_L(x)}x f(x),
 \qquad
 {\cal H}(f)=\frac1{V-U}\sum_{x\in I}\frac{W_L(x)}x f(x).
$$
Write $d\le k$ for a positive integer prime to 6. Use the two operators
$$
 Bf(y)=\tfrac12 f(2y)+\tfrac32\mathbf1_{y\equiv2\bmod3}f((2y-1)/3),
 \qquad
 Af(y)=\sum_{\substack{e\ge1\\2^ey\equiv1\bmod3}}
           3\cdot2^{-e} f((2^ey-1)/3).
$$
These are respectively the shortcut and odd transfers. Each takes a function on $3^j d$ classes to one on $3^{j+1} d$ classes, preserving uniform means.

Let $\psi$ have period $d$ and mean zero. For $0\le r\le k/400$ we prove
$$
 \boxed{\quad
 |{\cal H}(\psi)|+|{\cal O}(B^r\psi)|
 \ll \|\psi\|_2\sqrt{\frac{r+\log^5(2d)}{k}} .
 \quad} \tag{1}
$$
All finite group norms use uniform probability. In particular $d\mathbf1_{x=b\bmod d}-1$ costs $\sqrt{d-1}$ in this norm, uniformly in the class. The result is for a logarithmic interval of length proportional to $k$. A single short interval is outside its scope.

## 2. A mixing estimate for the finite factor

Let $G$ have probabilities $2^{-e}$ on $e\ge1$. On $\mathbb Z/d$ use
$$
 F_e(t)=(3t+1)2^{-e},\qquad Kf(t)=\mathbb E f(F_G(t)).
$$
Every map is a permutation. For $f$ of mean zero we have
$$
 \|K^a f\|_2\ll\exp(-ca/\log^5(2d))\|f\|_2 . \tag{2}
$$
The case $d=1$ is trivial. For $d\ge5$ set $l=\lceil\log_2 d\rceil$, $H=\lceil2\log_2(l+1)\rceil+5$. With $2l$ independent gaps, reverse their order, put $p_i=\sum_{u\le i}G_u$ in that order and use $b_j=G_{2j-1}+G_{2j}$. The affine output at $t$ is
$$
 3^{2l}2^{-p_{2l}}t+\sum_{i=1}^{2l}3^{i-1}2^{-p_i}.
$$
After conditioning on the pair sums the slope is fixed, and the characteristic function of the offset factors over independent splits. We bound it at any frequency $\xi\ne0$.

Put $\alpha_j=\xi 3^{2j}2^{-p_{2j}}/d\bmod1$ for $0\le j<l$, with modular division before dividing by $d$. With probability at least $3/4$ all sums $b_j$ are at most $H$, by $l(H+1)2^{-H}<1/4$. On this event some $\|\alpha_j\|_{\mathbb R/\mathbb Z}>\epsilon=(20+2^{H+1})^{-1}$. Otherwise take least absolute numerators $c_j$ over $d$. Then $2^{b_j}c_j=9c_{j-1}$ for each $1\le j<l$, since the difference is divisible by $d$ with modulus below $d$. This forces $2^{2(l-1)}\mid c_0$ although $0<|c_0|<d\le2^{2(l-1)}$.

Take the first such $j$ when it exists. Its definition uses only $b_1,\ldots,b_j$. With probability at least $3/16$ it exists and $b_{j+1}=3$. The two equiprobable splits then change the offset phase by the residue corresponding to $\alpha_j/4$, in the modular sense. Its distance from zero is at least $\epsilon/4$ by multiplication by four. The squared magnitude of the conditional characteristic function is at most $1-c'\epsilon^2$ on this event. Thus its expectation is at most $1-c'' l^{-4}$, uniformly in $\xi\ne0$.

For fixed sums the nonzero input characters go to distinct characters, multiplied by their conditional offset coefficients. Jensen in the sums and Parseval give $\|K^{2l}f\|_2^2\le(1-c''l^{-4})\|f\|_2^2$. Iteration proves (2).

## 3. Changing the trit depth at finite cap

Write $\rho_i=A^i1$, with trit Haar probability on $\mathbb Z_3$. We use two paper inputs.

* The [trit difference estimate](../atg/trit-flux.md#2-a-short-entropy-proof-of-the-clock-comparison-used-here) gives $\|\rho_j-\rho_h\|_1\ll_A h^{-A}$ for every $j\ge h\ge1$ and every $A>0$. The limit $\rho$ in $L^1$ is stationary, since $A$ contracts that norm. Moreover $\rho_j$ is its conditional density at depth $j$. The first $j$ trits of the affine output at any later date depend only on the final $j$ gaps.
* The unit floor $\rho_i(z)\ge c_0>0$ for $i\ge1,\ 3\nmid z$ is [Lucas Valbuena, *A positive semicontinuous density for the Syracuse stationary law*, Corollary 1.2](https://raw.githubusercontent.com/x1xhlol/collatz-two-coordinate-obstruction/a7275d5a73814d3d9a400c6fe6577de9542b03a3/paper/positive-stationary-envelope.tex). In particular
$$
              \rho_j\ge(c_0/2)\rho_h\qquad(j\ge h\ge1).
$$
Indeed $\rho_1\le2$ vanishes off the units. Apply $A^{h-1}$ to the corresponding estimate at depth $j-h+1$ against $\rho_1$.

Take $N=\lfloor k/100\rfloor$. For $0\le i\le N$, let $S_i(z,t)$ equal $\mathcal O(3^i d\,\mathbf1_{x\equiv z\bmod3^i,\ x\equiv t\bmod d})$. These are nonnegative and bounded uniformly, by counting the progression against $1/x$. The average over the three trit lifts of $S_i$ is $S_{i-1}$ for $i\ge1$. For $0\le i<N$ we also have
$$
 S_i(z,t)=P S_{i+1}(z,t)+R_i(z,t),\qquad
 \|R_i\|_\infty\ll1/k, \tag{3}
$$
where $P$ moves **both** coordinates by the same $F_G$ and takes expectation. The next trit in $F_G(z)$ is determined since the numerator uses $3z$.

To check (3), split the odd inputs by $e=v_2(3x+1)$. For fixed $e$ the odd endpoint $y=(3x+1)/2^e$ ranges exactly over the class $(F_e z,F_e t)$ at the next depth in the transformed interval. Its inverse is a positive odd integer, since the prescribed trits give $2^e y\equiv1\bmod3$. All steps from $x\in I$ through this endpoint are internal for large $k$. Thus $W_L(x)/x=3\cdot2^{-e}W_L(y)/y$ and the coefficient after normalization is $2^{-e}$. For $e\le k/16$, changing the transformed interval to $I$ costs $O((e+1)/k)$ in the normalized mean before the coefficient. Both interval ends are well above $3^N d$, so this follows by harmonic summation along the one progression. For larger $e$ use that the input lies in one class modulo $2^{\lfloor k/16\rfloor}3^i d$ and $W_L\le1$. This and the geometric tail of the right side cost exponentially little. Summing proves (3).

## 4. Testing against the same terminal value

Take a function $\phi$ at depth $1\le m\le N/2$ supported on trit units, of mean zero in $t$ at every $z$, and satisfying
$$
       \|\phi(z,\cdot)\|_{2,t}\le M\rho_m(z).
$$
We claim
$$
       |{\cal O}(\phi)|\ll M\sqrt{(m+\log^5(2d))/k}.             \tag{4}
$$
Start the Markov chain $Y_i=(Z_i,t_i)$ for $P$ in the stationary law $\rho(z)\,dz$ times uniform probability on $\mathbb Z/d$. This product is stationary because every $F_e$ permutes the finite factor. Use
$$
       \Phi_j(Y_j)=\phi(Y_j)/\rho_j(Z_j),\qquad m\le j\le N,
$$
with value zero off the units. The finite-coordinate norm is $O(M)$ at every $Z_j$. The change of density and the lift identity give the same value
$$
          \mathbb E[\Phi_j(Y_j) S_j(Y_j)]={\cal O}(\phi)
                 \qquad(m\le j\le N).
$$

For $j-i=b\ge2m$ put $h=\lfloor b/2\rfloor$. Replacing $\Phi_j$ by $\phi/\rho_h$ costs $O(M(1+b)^{-3})$ in stationary $L^2$. In fact the squared error is bounded by a constant times
$$
 M^2\int_{\mathbb Z_3^\times}
       \min(\rho_j^2,\rho_h^2)\rho_j(1/\rho_j-1/\rho_h)^2\,dz
       \ \le\ M^2\|\rho_j-\rho_h\|_1 .
$$
Here we used both comparisons to $\rho_m$. After replacement, reveal the last $h$ random gaps. These determine the $h$ trits at time $j$ entirely. The remaining finite-coordinate function at time $j-h$ has zero mean and norm $O(M)$, since the revealed maps are permutations. Apply (2) over the first $b-h$ transitions, using the uniform finite marginal at $i$ and Cauchy–Schwarz. This proves
$$
 |\mathbb E\Phi_i(Y_i)\Phi_j(Y_j)|
   \ll M^2\big(e^{-cb/\log^5(2d)}+(1+b)^{-3}\big).
$$
At smaller gaps the bound $O(M^2)$ suffices. Consequently for $m\le v\le N$,
$$
 \left\|\sum_{j=m}^v\Phi_j(Y_j)\right\|_2
      \ll M\sqrt{N(m+\log^5(2d))}.
$$

Iterating (3) after multiplying by $\Phi_j$ gives, by the Markov property,
$$
\begin{aligned}
 (N-m+1){\cal O}(\phi)
  &=\mathbb E\left[S_N(Y_N)\sum_{j=m}^N\Phi_j(Y_j)\right]\\
  &\quad+\sum_{v=m}^{N-1}
        \mathbb E\left[R_v(Y_v)\sum_{j=m}^v\Phi_j(Y_j)\right].
\end{aligned}
$$
The terminal norm and the sum of the uniform error bounds are $O(1)$. The partial-sum estimate proves (4). In particular the $O(1/k)$ errors in (3) are charged **after** grouping all earlier tests, so they do not accumulate to a constant in (4).

## 5. Shortcut and full averages

First $\mathcal O(\psi)$ obeys the bound (1) with $r=0$. Indeed (3) at $i=0$, integrated against $\psi$ in the finite factor, gives $\mathcal O(A\psi)+O(\|\psi\|_2/k)$. At each trit $A\psi$ has zero finite mean and finite norm at most $\rho_1(z)\|\psi\|_2$, as each contributing map of the finite factor is a permutation. Apply (4).

For $r\ge1$ remove the all-even term $2^{-r}\psi(2^r y)$ from $B^r\psi$. The remaining term vanishes off trit units, has zero finite mean and has finite-coordinate norm at most $(B^r1-2^{-r})\|\psi\|_2$. We have
$$
                B^r1-2^{-r}\ll\rho_r .
$$
To see this write $B=E+C$ with $E f(y)=f(2y)/2$. Then $B\rho=\rho$ by splitting the first term from $A\rho=\rho$. Also $C1\le C'\rho$ by the unit floor. The sum $\sum_{j<r} 2^{-j} B^{r-1-j} C1$ equals $B^r1-2^{-r}$ and is at most $2C'\rho$ almost everywhere. Average on the first $r$ trits. This proves the claim and allows (4) with $m=r$. The all-even term is handled by the $r=0$ comparison.

Finally split $x=2^v y$ with $y$ odd in $\mathcal H(\psi)$. Because $W_L(2^v y)=W_L(y)$ in this range,
$$
 \mathcal H(\psi)=\sum_{v\ge0}2^{-v-1}\mathcal O(\psi(2^v\,\cdot))
                        +O(\|\psi\|_2/k).
$$
Indeed for $v\le k/16$ the changed endpoints cost $O((v+1)\|\psi\|_2/k)$ before the coefficient by the same progression estimate as in (3). Larger $v$ are negligible using $\|\psi\|_\infty\le\sqrt d\,\|\psi\|_2$ and the density bound for multiples of $2^{\lfloor k/16\rfloor}$. This proves (1).

## 6. Use and limitations

The [negative lift test](negative-lifts.md) needs the difference between a single progression and unrestricted sampling even after a prescribed number of shortcut steps. With $d=2^D-1$, $D$ odd and $d\le k^{9/10}$, the error in (1) for the normalized impulse is $o(1)$ simultaneously for all $r\le D$. The proof allows every cap $L\ge3X$. It does not give a bound on an arbitrary isolated input, or on the remaining weighted sum at low real sizes.

The comparison uses the exact $3x+1$ inverse and the unchanged first-exit weight. A $3x-1$ departure at 1 has expansive factor $3/2$ in the analogous weight. For $3x+5$ the nominal predecessor $(2y-5)/3$ at $y=1$ is negative. The trit transfer in (3) cannot be reused unchanged for either control or after redirecting an edge.

Mali's corpus search used *Collatz invariant positive labels arithmetic progression density odd modulus asymptotic mixing*. A related earlier problem is [Wirsching, *On the problem of positive predecessor density in 3n+1 dynamics*](https://doi.org/10.3934/dcds.2003.9.771). The quantitative statement here concerns a finite-cap weight on an interval of growing logarithmic length. The trit input and normalization used above are specified in §3.

**Stronger comparison.** The [offset paper, Theorem 3](https://principia-math.com/api/ws/files/ab642b0e7787de69bb8c5e1ab1be5ae7#page=3) already gives strong simultaneous mixing for an extra odd factor. The [newer elementary derivation](../atg/odd-factor.md) applies to individual octaves and permits an odd modulus up to a small power of their bottom endpoint. That range is stronger than (1). The stationary proof here supplies an independent comparison by averaging over the trit depth.

The [finite replay](checks/negative_lifts.py) checks the small-phase divisibility alternative over all nonzero frequencies for six moduli through $131071$. It also checks the stated tail inequality for the pair sums at those sizes. These are checks on the finite arithmetic in §2.
