# A uniform bound on small radicals near a positive trajectory

**Paper upper for boundedness.** A shortcut orbit starting at $A$ spends at most a constant number of its first $\lfloor0.01\log_2 A\rfloor$ dates near rational numbers of atypically small radical, in the precise sense below. The constant is independent of $A$, of the parity word and of an eventual cycle or escape. This removes a family of sustained-growth paths, and permits an arithmetic restriction on the residual origins in the actual high-cap matrix upper. The remaining large-radical case is open.

[Integer checks](radical_windows.py) · [Data](radical_windows.json) · [Arithmetic report](handoffs/radical-windows.json) · [Origin report](handoffs/radical-origins.json)

## 1. Result and relation to ATG

Use the shortcut $T$, with $T(x)=x/2$ on even positives and $(3x+1)/2$ on odds. Let $x_i=T^i A$, $p_i$ be the number of odd departures **before** $i$, and use binary logarithms. For a positive integer $n$ put
$$
 R(n)=\prod_{p\mid n,\,p>3}p.
$$
At the integer $x$ let $m(x)$ be the number of reduced positive fractions $v/w$ with $v,w$ odd, $w\le x$, and
$$
 \boxed{\qquad
 R(vw)(1+|v/w-x|)\le x^{9/10}.
 \qquad}                                                          \tag{1}
$$
We call each such pair of a date and a fraction a mark. The point $v/w=x$ is allowed if $x$ is odd. At an even $x$ the choice $v/w=x+1$ counts whenever $2R(x+1)\le x^{9/10}$.

**Local theorem.** For an absolute constant $B$,
$$
 \boxed{\displaystyle\sum_{0\le i\le\lfloor(\log A)/100\rfloor}m(x_i)\le B.}
 \tag{2}
$$
In fact any fixed positive power saving in (1) works with a sufficiently short positive multiple of $\log A$. The denominator bound may be replaced by $w\le x^b$ for any fixed $b>0$, with constants depending on $b$ and the saving.

**Time bounds.** In every shortcut segment of length $N\ge1$,
$$
 \sum_{0\le i<N}m(x_i)\log(2x_i)\ll N+\log(2A).                      \tag{3}
$$
If the segment has distinct vertices, there is a uniform upper
$$
 \sum_{0\le i<N}m(x_i)\ll \frac{N}{\log(2N)}.                       \tag{4}
$$
On any path with $\liminf_i(\log x_i)/i>0$, the upper improves to $O_A(\log(2N))$, allowing the constant to depend on the rate and onset.

Thus an unbounded orbit with more than order $N/\log N$ marks on a subsequence cannot exist. Nor can one with a positive lower exponential growth rate and more than order $\log N$ marks on a subsequence. Restricting (1) to $x$ itself at odd dates gives both exclusions for the original integers. [Principia n-0761b91ac5](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0761b91ac5) already gives a conditional fixed-window radical estimate and density zero among odd departures. The issue addressed here is the growing time window, including all the indicated nearby rational numbers and a bound independent of the orbit.

The arithmetic input is a **joint** radical inequality. Separate three-term $abc$ bounds would pay for the same primes several times. The proof of [OpenAI, *Vojta's conjecture and strong Bombieri–Lang*, Theorem A](https://github.com/openai/math/blob/d8a83e95f278/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L212-L250) uses the arithmetic tensor method. See [its account of adelic comparison and the shared position](https://github.com/openai/math/blob/d8a83e95f278/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L606-L632). There, local approximations use different linear combinations at different primes, and the cost of adjoining a block is bounded jointly. Our use is downstream of that theorem. We form the points of a product of marked lines from actual Collatz prefixes.

## 2. Which external estimate is used?

For fixed $h\ge1$ and $\varepsilon>0$, there are a nonzero polynomial $P\in\mathbb Q[Y_1,\ldots,Y_h]$ and a constant $C$ such that for reduced positive fractions $y_j=u_j/d_j\ne1$ with $P(y)\ne0$,
$$
 \left(\prod_{j=1}^h H_j\right)^{1-\varepsilon}
    \le C\,\operatorname{rad}\left(\prod_{j=1}^h u_jd_j|u_j-d_j|\right),
 \qquad H_j=\max(u_j,d_j).
 \tag{5}
$$
Here $\operatorname{rad}$ includes every prime and counts it once over the entire product.

For the reduction take $X=(\mathbb P^1)^h$ over $\mathbb Q$, with the union of the coordinate divisors at $0,1,\infty$. This smooth proper integral variety has a reduced normal crossings boundary, since one boundary coordinate per factor can vanish locally. The canonical bundle has multidegree $(-2,\ldots,-2)$ and the boundary has multidegree $(3,\ldots,3)$. Thus the log canonical bundle is $\mathcal O(1,\ldots,1)$, also taken as the ample bundle in the error term. Its height is the sum of the logarithmic heights of the fractions. Use the product model over $\mathbb Z$, rational points of degree one and no finite excluded primes. The discriminant term vanishes, and the truncated count is precisely the logarithm of the radical in (5), even when several boundary coordinates meet at one prime. Take any nonzero affine equation vanishing on the proper exceptional set in this chart. Exponentiating gives (5).

The [Lean solution, lines 40–61](https://github.com/openai/math/blob/d8a83e95f278/lean/OAI/NumberTheory/Vojta/Main.lean#L40-L61) proves the bounded-degree truncated inequality. [Andrew Sutherland's independent report](https://math.mit.edu/~drew/vojta/) and [the comparator log](https://math.mit.edu/~drew/vojta/logs/TruncatedVojta.judge.log) concern this revision. OpenAI also provides [a direct joint radical statement](https://github.com/openai/math/blob/d8a83e95f278/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/JointRadical.lean#L23-L41) and [a proof](https://github.com/openai/math/blob/d8a83e95f278/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean#L19-L25). We use the paper form (5) as an external theorem and did not rerun the external Lean build.

For related applications see [van Rijn on square-full sums and differences](https://hexagonmath.org/2612.02061v1), in particular the [existing polynomial grid argument](https://github.com/royvanrijn/jacobian-research/blob/6f4b70168ca5613fe06c02062d35f09acc12c220/SquareFull/Grid.lean#L58-L88), and [the two-point use for spacing of powerful numbers](https://hexagonmath.org/2612.02694v2). Here the grid is formed **before** taking adjacent ratios. Merely selecting many input dates need not give distinct normalized values without a divisibility check.


## 3. The joint radical proof

Normalize the states by
$$
 z_i=\frac{2^i x_i}{3^{p_i}},\qquad
 z_{i+1}-z_i=\begin{cases}2^i/3^{p_i+1}& x_i\text{ odd},\\
                              0&x_i\text{ even}.\end{cases}
 \tag{6}
$$
The exact increments are units away from $2,3$ when nonzero. In particular $0\le z_i-A\le i2^i$. In the window of (2) we have $A^{0.99}\le x_i\le A^{1.01}$, by $x/2\le T(x)\le 2x$. Work first with sufficiently large $A$.

For a mark at date $i$ put $U=2^i v/(3^{p_i}w)$. All resulting numbers are **distinct**. The binary valuation of $U$ is exactly $i$, and distinct fractions at one date remain distinct. Split the marks into the 91 bins
$$
 A^\theta\le 1+|v/w-x_i|<A^{\theta+0.01},
 \qquad \theta\in\{0,0.01,\ldots,0.90\}.
$$
These suffice since $1+|v/w-x_i|\le A^{0.909}$. In each bin
$$
 R(vw)\le A^{0.909-\theta},\qquad
 |U-A|\le A^{\theta+0.021}.                                        \tag{7}
$$
The second estimate follows from (6) and the triangle inequality.

Choose 20 distinct marks in one bin in any order. Apply (5) with $h=19$, $\varepsilon=1/1000$ to $y_j=U_{j+1}/U_j$. We have
$$
 |1-y_j|\le A^{-0.978+\theta},\qquad H_j\le A^4.
$$
Indeed $U_j=(1+o(1))A$, while before reduction $w\le x_i,\ v\le 2x_i^2,\ 2^i\le A^{0.01},\ 3^{p_i}\le A^{0.016}$. Outside $2,3$, every prime in any $u_jd_j$ divides one of the 20 products $vw$. Also $0<|u_j-d_j|\le H_j A^{-0.978+\theta}$. Thus, if $P(y)\ne0$, (5) and (7) give
$$
 \left(\prod_j H_j\right)^{1-\varepsilon}
 \le 6C A^{20(0.909-\theta)-19(0.978-\theta)}\prod_j H_j .
$$
This fails for large $A$ since
$$
 19(0.978-\theta)-20(0.909-\theta)-4\varepsilon\cdot19
    =0.326+\theta>0.                                               \tag{8}
$$

Consequently every such tuple in a bin is exceptional. Substitution of the ratios in $P$ and clearing monomial denominators gives a **nonzero** polynomial $Q(U_1,\ldots,U_{20})$. Indeed the ratios can be prescribed on the torus by taking the first coordinate to be 1 and the others to be successive partial products. Let $d$ be the maximum degree of $Q$ in a single variable. If the bin contains at least $20(d+1)$ marks, take 20 disjoint subsets of $d+1$ normalized values each. Every point of the resulting Cartesian grid must annihilate $Q$. Univariate interpolation in one coordinate at a time contradicts $Q\ne0$. Summing over the bins and absorbing the finite range of smaller $A$ proves (2). No value of $B$ is extracted.

For (1) with exponent $1-\delta$, $0<\delta<1$, put $\xi=\delta/10$ and replace the window factor and bin width by $\xi$. The two relevant upper exponents become $1-\delta+\xi-\theta$ for the radical and $-1+\theta+3\xi$ for $|1-y_j|$. For denominators through $x^b$, $H_j\le A^{3b+4}$ suffices. Taking $k>2/\delta$ marks gives a margin before the $\varepsilon$ loss of
$$
 k(\delta-4\xi)-(1-\theta-3\xi)>0.
$$
Choose $\varepsilon$ sufficiently small and apply the same interpolation.

## 4. From windows to single paths

Associate to each mark at $i<N$ the integer dates from $i$ through $i+\lfloor(\log x_i)/500\rfloor$, inclusive. The overlap at a given date is bounded by $B$. Indeed, choose the earliest contributing start $i$. All other contributing starts are in the window of (2) from $x_i$. The lengths are $\gg\log(2x_i)$ and the union has size $O(N+\log(2A))$ since $x_i\le2^iA$. This proves (3).

For (4), if $\log A>2N$, all $x_i\ge A^{1/2}$ and (3) gives $O(1)$ marks. Otherwise the dates with $x_i\le\sqrt N$ cost at most $B\sqrt N$ by distinctness, and all other marks cost $\gg\log(2N)$ each in (3). For positive lower exponential rate, apply (3) through each dyadic date $2^j$. On its last half all $\log x_i\gg 2^j$ once $j$ is large, giving $O(1)$ marks per such block.

For example an all-odd climb from $2^h-1$ ends after $h$ shortcuts at $3^h-1$, and the fraction $3^h/1$ counts there for $h\ge2$. Such endpoints are subject to the same bounds. For context see [Rozier, *Are the Collatz and abc Conjectures Related?*, Theorem 2.1](https://arxiv.org/pdf/2306.15284) on parity patterns with one even term and [Principia n-33e39fb8ca](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-33e39fb8ca) on post-Mersenne trajectories. The time bounds here cover arbitrary surrounding words.

### 4.1. A stronger necessary condition for sustained growth

For odd $a$ use $Sa=(3a+1)/2^{e(a)}$, $e(a)=v_2(3a+1)$, and write
$$
 E_t=\sum_{i<t}e(S^ia),\qquad R_t=3^t/2^{E_t},\qquad
 W_t=\prod_{i<t}\frac{3S^ia}{3S^ia+1},\qquad S^ta=aR_t/W_t.
$$
The subscript on $R_t$ distinguishes the pure multiplier from the radical $R(n)$. Use any $D(x)\ge1$ with product at most $C_D$ along each simple odd path, e.g. $1+K\,2^{-\lfloor(19/20)\log x\rfloor}$ for fixed $K>0$. We use $W_t\ge c_0>0$ on such paths, as proved by [elementary path packing](critical-origin.md#2-why-the-extra-product-is-affordable). In particular $E_t\le\gamma t+\log a+O(1)$ with $\gamma=\log 3$.

Let $C_1\ge1$ be a constant valid in (3). Suppose some orbit has $\liminf_{t\to\infty}(\log S^ta)/t\ge\lambda>0$. For $0<\eta\le\lambda/(8C_1)$ there must then exist arbitrarily large odd $a$ coprime to 3 satisfying **simultaneously for all $t\ge1$**
$$
 R_t(a)> 2^{\lambda t/2}
       \prod_{i<t}D(S^ia)
       \prod_{j<E_t(a)}(2T^j a)^{\eta m(T^ja)} .                    \tag{9}
$$
Here $a$ may be a later origin on the given orbit.

Indeed this orbit is simple. On any tail starting at a fixed odd $a_0$, $\log R_t$ has lower asymptotic rate at least $\lambda$, whereas the last product costs at most $\eta C_1(\gamma t+O_{a_0}(1))$ bits. The ratio of the two sides of (9) tends to infinity. Take its last minimum over positive odd-step indices. Every forward ratio there is strictly greater than one and is exactly the ratio for the shifted origin. Its state is prime to three after an odd step. Taking arbitrarily late tails proves the claim.

In particular every such $a$ has no mark in its first $\lfloor c_\eta\log a\rfloor$ shortcut dates for some $c_\eta>0$. All odd endpoints exceed $a$ and the intervening even states are at least the next odd state. A mark at $j$ enters the product by odd time $t\le j+1$ and costs $\ge\eta\log a$ bits, while $R_t\le(3/2)^t$. This proves the assertion for any fixed $0<c_\eta<\eta/\log(3/2)$ and sufficiently large $a$. Also a positive lower rate on odd dates gives a positive lower rate on shortcut dates by the bound on $E_t$ and the same intervening-even observation. Thus the logarithmic count in §4 applies.

An upper opposite to (9) at one time for every sufficiently large unit would rule out this rate. We do not have that upper. A fixed positive $\eta$ has no justification here for all escaping paths of zero lower exponential rate.

## 5. A finite test for boundedness, with the same power on the actual cells

Define a positive odd $a$ to be **clean** if
$$
 \sum_{j=0}^{r(a)}m(T^ja)=0,\qquad r(a)=\lfloor\sqrt{\log a}\rfloor .
$$
For an integer $Y\ge2$ take the least clean odd $a<Y$ prime to three with a finite first crossing $\ell=\min\{i:S^ia\ge Y\}$ and
$$
 R_t(a)>\prod_{i<t}D(S^ia)
 \quad(1\le t\le\ell,\ \ S^ta\text{ clean or }t=\ell).             \tag{10}
$$
Call the least such $a$ $A_*(Y)$, with value $Y$ if there is none. Relative to the [earlier upper](critical-origin.md), this restricts starts and enforces strict growth at clean dates and at the crossing. The earlier version enforced it at every endpoint. These are different tests.

The crossing can be found or ruled out by simulating until the first visit at or above $Y$ or a repeated value. The cleanliness test is finite, for $v\le2x^2$ in (1). Thus with the rational choice of $D$ in §4.1 this is a finite integer test. Its value need not be assumed monotone. If one omits the crossing requirement in (10) at a nonclean endpoint, the resulting smaller cutoff is nondecreasing by truncation and the conclusions below still hold.

**Extraction.** If an odd $b<Y$ reaches $Y$ or higher in odd steps then, uniformly in $Y$,
$$
 A_*(Y)\ll_D b\,2^{O_D(\sqrt{\log(2b)})}\ll_D b^{1.1}.
 \qquad
 A_*(Y)\ll_D b\quad\text{if }Sb\text{ is clean}.                    \tag{11}
$$

Indeed write $z_i=S^i b$ just in this proof, with $\ell$ the first crossing. Among the indices $1\le i\le\ell$ with $z_i$ clean, together with $\ell$ in all cases, take the **last** minimizer $s$ of
$$
 U_i=\frac{R_i(b)}{\prod_{j<i}D(z_j)}.
$$
If $s<\ell$, the ratios $U_{s+t}/U_s$ at later test dates give exactly (10) from $z_s$. It is a unit because $s>0$. If $s=\ell$, use $A_*(Y)\le Y\le z_s$. For every candidate index $i$,
$$
 A_*(Y)\le z_s
     = b\,U_s\frac{\prod_{j<s}D(z_j)}{W_s}
     \le (C_D/c_0)z_i.                                             \tag{12}
$$
This proves the last part of (11) by taking $i=1$.

To find a small candidate in general take $H=\max(2b,H_0)$ with $H_0$ a sufficiently large absolute constant. Put $u=\lceil 10(B+1)\sqrt{\log H}\rceil$. If $Y\le2^{u+1}H$, use $\ell$. Otherwise take the odd state $z$ just after the last state below $H$ on the path to the crossing. Thus $H\le z\le2H$, and $z$ is at a positive index. The $u$ odd states starting at $z$ lie below $2^{u+1}H$ by the growth bound $Sx\le2x$, and stay at least $H$. They are reached within $\gamma u+O(1)$ shortcuts since $W_i(z)\ge c_0$, $z\le2H$ and $S^iz\ge H$ there. Their forward test windows have lengths at most $3\sqrt{\log H}$ for large $H$, so all lie in the shortcut window (2) from $z$. At most $B$ marks occur there. Each mark spoils at most $3\sqrt{\log H}$ chosen starts since they occur at distinct shortcut dates. At least one is clean. Using its index in (12) proves (11).

For example, a path satisfying (10) also has
$$
 \frac{R_t(a)}{\prod_{j<t}D(S^ja)}
   > 2^{-O_D(\sqrt{\log(2S^ta)})},\qquad 1\le t\le\ell.
$$
At a nonclean interior date use the same construction starting at $S^ta$ to locate a later clean date or the crossing at height $\le S^ta\cdot2^{O(\sqrt{\log(2S^ta)})}$. The normalized multiplier between these dates is at most the height ratio by $W\le1$ and $D\ge1$. Then (10) proves the claim. Thus a deep nonclean dip is also excluded.

The estimate (11) already proves that
$$
 A_*(Y)\longrightarrow\infty\quad\Longleftrightarrow\quad
 \text{every positive trajectory is bounded}.                        \tag{13}
$$
In fact a single unbounded positive orbit, after reaching its first odd value $b$, would bound $A_*(Y)$ uniformly for $Y>b$. Conversely if all are bounded there is a common finite bound for the orbits of the first $M$ starts, forcing $A_*(Y)>M$ above that bound. The same reasoning shows that unboundedness of the cutoff on just a subsequence suffices.

### 5.1. Cost of the starts where $Sb$ is not clean

For every $\epsilon>0$ the number of $x\le A$ with $m(x)>0$ is
$$
 O_\epsilon(A^{0.9+\epsilon}).                                     \tag{14}
$$
Group $1+|v/w-x|$ into dyadic ranges $[H,2H)$ through $A^{0.9}$. Each fraction has $O(H)$ possible $x$, and $n=vw\le2A^3$, $R(n)\le A^{0.9}/H$. For any $\alpha>0$ the number of fractions in the range is bounded by
$$
 (2A^3)^\alpha(A^{0.9}/H)^{1+\alpha}
 \sum_{n\ge1}\frac{\tau(n)}{n^\alpha R(n)^{1+\alpha}},
$$
where $\tau(n)$ counts divisors. The series is finite. The Euler factors at 2 and 3 converge and each other factor is $1+O_\alpha(p^{-1-2\alpha})$ by summing the powers of $p$. Multiplying by $O(H)$ and summing proves (14) with $\alpha$ sufficiently small.

Consequently, among odd $b\in[A,2A)$ with $e(b)=1$, at most $O(A^{0.905})$ have $Sb$ nonclean. On this set the map $b\mapsto Sb$ is injective. Any witness to the failure appears within $0.001\log A$ further shortcuts for sufficiently large $A$, at a value at most $A^{1.002}$. Each additional shortcut has at most two preimages. Apply (14) with $\epsilon=0.001$ and sum the geometric costs of the preimages. The total exponent is at most $0.001+1.002(0.901)<0.905$.

### 5.2. Applying the price to the overlap matrix and trit row

For $X=2^k$, $N=X/32$ take uniform cells $x=n+j$ with $X\le n<2X$, $0\le j<N$. For integer $L\ge3X$, let $\tau_L$ be the first shortcut date above $L$, $F_L$ the exit value, $b_L$ the bit of no exit, and $H_X(b_L)$ its matrix on these cells. Set $Y=\lfloor(2L-1)/3\rfloor+1$ and $A_*=A_*(Y)$. At $L\ge X^2$ we have
$$
 \boxed{\displaystyle
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN}
 +\sqrt k\sum_{y>L}\max_d\Pr\{\tau_L(x)=d,\ F_L(x)=y\}
 \ll_D A_*^{-0.0691}.}                                           \tag{15}
$$
Here $\mathbf J$ is the all-ones matrix of rank one, denominator exponent zero, with divisible error zero. This retains the power of the previous upper. At $L\ge3X$ the late part satisfies
$$
 \Pr(k<\tau_L(x)<\infty)\ll_D A_*^{-0.0691}+X^{-0.025}.             \tag{16}
$$
For the [heavy trit sum](record-upper.md#1-the-upper), with its own target $Y$ and arbitrary odd depth $n\ge1$, one also has
$$
 B(Y,n)\ll_D A_*(Y)^{-0.0691}.                                    \tag{17}
$$

To verify these claims use the [record-cap estimates (4)–(6)](../research/record-cap.md#2-splitting-one-actual-trajectory). Their exponent uses [Principia n-47764ec960, Theorem 1](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). At high caps each split $b$ is $O(X)$ and hence $<Y/4$ for large $X$. It reaches $Y$ or higher in odd steps since $Tz>L$ requires an odd $z\ge Y$ on an exit. The strict prefix screen $317p_i(b)>200i$ through exit forces $e(b)=1$, as otherwise the first two steps violate it. At most $O(A^{0.93088})$ such $b$ occur per $[A,2A)$. Each contributes at most
$$
 O\left(\frac1b+\frac{\sqrt k}{b\sqrt{1+(k-\log b)_+}}\right)
$$
to (15), since each has a unique exit value and the first term of (15) equals the fraction of finite exits.

For $Sb$ clean, (11) forces $b\gg_D A_*$. For all other splits $b\gg_D A_*^{1/1.1}$ and §5.1 applies. The square roots cancel up to a constant at $b\le\sqrt X$. Above that point the loss $\sqrt k$ is absorbed using
$$
 1-0.93088>0.0691,\qquad
 (1-0.905)/1.1>0.0691 .
$$
Summing the two geometric tails proves (15). For (16) use [the linear-cap bound (2)](../research/record-cap.md#1-statement-and-construction) through $H=\lfloor\sqrt X\rfloor$. The same proof prices the retained list, and $H^{-0.0691}\ll X^{-0.025}$.

Finally in [the trit bound (10)](record-upper.md#41-extending-the-short-part-through-five-thirds-of-the-available-bits) use cutoff $Y/4$. Each retained $b$ satisfies $e(b)=1$ since $E_1<317/200$ and reaches the target. Its total cost is at most $2/b$ by return accounting. The same two tail estimates apply and the discarded power of $Y$ is absorbed since $A_*(Y)\le Y$. This proves (17). The three estimates also work with power $0.05$ using only the elementary counts in the cited bounds in place of the mixed Fourier input.

Thus a cofinal sequence $A_*(Y)\to\infty$ gives the official boundedness step by (13), or via (15) and [the checked all-ones implication](../lean/ATG/OnesError.lean) for $Y$ taken from the indicated caps. Neither proof needs cycle exclusion.

## 6. What the unit increments alone leave unpaid

Take consecutive **odd** normalized states $U_i=2^{E_i}S^ia/3^i$. For $x_i=S^ia$ the adjacent ratios are $(3x_i+1)/(3x_i)$. Their numerator minus denominator is 1. The prime support outside $2,3$ is contained in the support of $\prod_{i=0}^h x_i$. This is the most favorable case for paying the differences. Yet
$$
 \frac{\prod_{i<h}(3x_i+1)}{\prod_{i\le h}x_i}
       =\frac{2^{E_h}}a.                                          \tag{18}
$$
Hence estimating each radical by its argument gives a useful excess only after paying the initial height of $a$. Even if the tuple avoids the exceptional set, the allowed $\varepsilon\sum_{i<h}\log(3x_i+1)$ loss is quadratic in $h$ on a fixed path of sustained exponential growth, while the logarithm of (18) is at most linear there. The theorem is for fixed dimension and fixed positive $\varepsilon$. In addition, fixing all the gaps puts the tuple on a rational curve, which may itself be exceptional for $h\ge2$.

The bin argument in §3 works because it has a fixed power saving per marked date, and it selects the dates freely before taking ratios. To close boundedness by this method one would need additional arithmetic control on the remaining high-radical paths, for instance enough forced marks to violate (3) or enough to prevent (10) for any fixed finite set of origins beyond a suitable target. No such forcing has been proved.

## 7. Reproduction and controls

Run `python radical_windows.py` in this directory. The [certificate](radical_windows.json) includes 27,648 checks of (6) and its versions with odd additions $-1,5$, and an exhaustive enumeration in (1) for $1\le x\le160$. It independently rechecks the enumeration by direct factorization through 34. The main exponent marks 159 states with 802 fractions in total. At this small scale every odd start below 64 has a mark in its cleanliness window. The shorter window in (2) has only one date here.

For the first-crossing checks the test uses $D$ in §4.1 with $K=1$ and integer targets $2$ through $64$. With exponents $1/2$ and $1/4$ in (1), 88 and 123 of 317 crossing paths respectively transfer to a passing origin below target by (12). At $Y=64$ the two cutoffs are 43 and 31. The code also checks the strict prefix comparisons at the selected clean indices using exact fractions. These checks exercise the construction. They give no effective upper on $B$ or asymptotic evidence about $A_*(Y)$.

The local theorem also applies to the fixed additions $-1,5$, with (6) changed by that fixed factor in the increment and constants adjusted. The argument depends on the affine law and its small addition. For comparison, planting an absorbing value at every $3^h$ leaves the elementary growth bound and the binary valuations of the normalized points intact. At these starts the normalized ratio becomes $2/3$ at every date, so (7) fails and the count in (2) grows without bound. The first-crossing and matrix deductions above are for $+1$ only.

Literature lookup used Mali's local corpus with the query “Collatz abc conjecture radical Mersenne orbit sparse rising runs logarithmic times”. The available corpus matched abstracts and citations. The references above give the theorem locations and the separate verification records. No new official Lean ledger entry is claimed here.
