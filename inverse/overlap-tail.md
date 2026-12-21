# Two overlapping parity windows before a late exit

**Paper upper bound on the actual late mass.** Use the [minimum notation](minimum-tail.md), including $\tau$, $m(x)$, $L\ge3X$, $X=2^k$ and $N=X/32$. As in [the exit distribution](../rigidity/exit-atoms.md), let
$$
 \lambda(y)=\frac{\#\{(n,j):k<\tau(n+j)<\infty,\ T^{\tau(n+j)}(n+j)=y\}}{XN}.
$$
Uniformly in the cap, for every $0<t\le1$,
$$
 \boxed{\qquad \sum_{0<\lambda(y)\le t}\lambda(y)\ll t^{41/1000}.\qquad}
 \tag{1}
$$
This improves the exponent $0.0346155\ldots-\epsilon$ for this particular distribution. The exponent $0.0500444\ldots-\epsilon$ for the smoothed sources in the cited argument remains stronger. The proof avoids changing the source at the critical scales $t\in[1/X,X^{-1/4}]$. The cost of horizontal motion between two actual clocks matters there.

A second conclusion is the direct high-minimum count, valid for every dyadic $X^{1/4}\le H\le X$,
$$
 \boxed{\qquad
 \#\{X\le x\le 2X+N-2:\ k<\tau(x)<\infty,\ m(x)\ge H\}
 \ll X H^{-42/1000}.
 \qquad}
 \tag{2}
$$
Thus the [minimum estimate](minimum-tail.md) extends with a smaller exponent up to $H=X$. At the other end, (1) allows the source measure actually computed by the matrix and includes the Hankel multiplicity of each start. Neither bound excludes one exit with a large probability. The latter could be carried by a single active fixed origin.

[Handoff](handoffs/overlap-tail.json) · [Integer replay](overlap_tail.py) · [Data](overlap_tail.json)

## 1. Cost of a parity interval

Use bits for logarithms, and put $\gamma=\log_2 3$, $\delta=1-H_2(1/\gamma)$, $\theta=\log_2(1/(\gamma-1))/\gamma$. The basic estimate is
$$
 D(v)=1-H_2((1+v)/\gamma)\ge
 \delta+\theta v+\kappa v^2,\qquad
 \delta>0.050,\quad 0<\theta<0.489,\quad\kappa=1.14.
 \tag{3}
$$
Indeed $D(0)=\delta$, $D'(0)=\theta$ and $D''(v)\ge4/(\gamma^2\ln 2)>2\kappa$. Endpoint values follow by continuity.

For a positive $p$-step segment where all heights exceed $H^{0.94}$, let $\Delta_i$ be the actual log-height changes on at most two consecutive pieces of lengths $p_i$. The corresponding slope changes $\gamma s_i-p_i$ for odd counts $s_i$ differ from them by at most $O(p_i/H^{0.94})$ by the product formula for the shortcut. For $p=O(k)$, $H\ge X^{1/4}$, the number of parity words with these prescribed counts is bounded by $2^{p-C+O(1)}$, where
$$
 C=\delta p+\theta\sum_i\Delta_i+
          \frac{\kappa}{p}\left(\sum_i|\Delta_i|\right)^2 .
 \tag{4}
$$
This follows by multiplying binomial bounds and applying (3) and Cauchy–Schwarz. Use a representative trajectory of a given class to evaluate $C$. Counting integers in any octave $[2^u,2^{u+1})$ then costs at most $O(2^{\max(u,p)-C})$ by the parity bijection. This holds even for $u<p$, since an individual word has at most one starting integer in an interval of length $2^p$.

## 2. Selecting the two clocks

Take dyadic $X^{1/4}\le H\le X$ and write $h=\log H$. We will bound the following two populations jointly.

* In (2), count starts with weight $1/X$.
* For (1) in this range, retain only late starts leading to an exit $y$ with $\lambda(y)\le1/H$ and give each its actual multiplicity divided by $XN$. Drop at cost at most $H^{-0.05}$ the trajectories with $m(x)\le H^{0.95}$. In fact there are at most $H^{0.95}$ possible minima and each determines a single exit. This does not assume a bound on the number of starts going through one minimum.

For each remaining start write $x_i=T^i x$, $R_i=\min_{0\le a\le i} x_a$ and $d=\tau(x)$. The integer
$$
 i+\lfloor\log\max(H,R_i)\rfloor
$$
begins at most at $k+1\le d$ and eventually reaches $d$ by time $d$. It increases by 0 or 1 since $x_{i+1}\ge x_i/2$. Choose its first equality to $d$ at time $b$, put $p=d-b$ and take $a\le b$ first attaining $R_b$. The two windows have length $p$ starting at $a$ and $b$.

Write
$$
 r=\log x_a,\qquad u=\log x_b,\qquad c=u-r\ge0.
$$
We have $p=\lfloor\max(h,r)\rfloor$ and $h\le p\le k+1$. The first window begins at a prefix minimum. The second ends at the actual exit.

### The price of changing the starting integer

For a prescribed class of trajectories with word counts on both windows, their entire normalized cost is at most
$$
 O\left(k^C 2^{-\max(C_a,C_b-c)}\right),
 \tag{5}
$$
where $C_a,C_b$ are (4) on the two windows, and $C$ is an absolute constant. We can choose classes so there are only polynomially many in $k$. A negligible exception costing $O(k^C H^{-0.045})$ is allowed here. The following gives the details.

First assume $b-a<p$. Classify by $p,b-a,\lfloor r\rfloor,\lfloor u\rfloor$ and the three odd counts on the consecutive segments with endpoints $a,b,a+p,b+p$. These counts determine the changes in (4) up to $o(1)$. The parameters are $O(k)$ because $x_b+1\le (3/2)^p(x_a+1)$. There are two cases.

1. **$r<h$.** This is only possible for (1). Each admissible value of $x_a$ determines a unique exit, carrying at most $1/H=2^{-p}$. The same holds separately for each value of $x_b$. Thus the integer count following (4) gives the smaller of $O(2^{-C_a})$ and $O(2^{\max(u-p,0)-C_b})$. Here $\max(u-p,0)\le c$. No counting factor depending on the actual time $b$ is needed.
2. **$r\ge h$.** We may assume $b\le C_1 k$ by the next paragraph. At fixed time $j=a$ or $b$ and fixed endpoint $z=x_j$, all previous states are at least $2^p$. If the odd count through $j$ steps is $s$, then
$$
 x\le2^j z/3^s\le x\exp(C_1 k/(3\cdot 2^p)).
$$
Since $X\le x<3X$, only a bounded number of $s$ are possible. Each allows $O(1+kX/2^p)$ starts. Each start has normalized weight at most $1/X$ in both populations. Sum over $j$. Thus each possible $z$ costs $O(k^2 2^{-p})$. At $a$ use $r<p+1$, and at $b$ use $u=r+c<p+c+1$.

**Bound on long prefixes above $H$.** Start with $D=4X$ and successively take $D'=\max(H,2^{\lfloor0.99\log D\rfloor})$. On first landing strictly below $D$, require descent below $D'$ within $\log D$ steps. The first landing at the initial stage is the original input. The sum of these deadlines is at most $100(k+2)$. Count only the first failure, with no cap condition. For a failing landing $z$, all states through the deadline after time zero are at least $D'$ and $z\ge D'$. The final log change is at least $-0.01\log D-1$. By (4), at most $O(k D^{1-0.045})$ such values of $z<D$ exist, using $\delta-0.01\theta>0.045$. At fixed first landing before this failure the preceding states are at least $D$. The same multiplicity calculation with $2^p$ replaced by $D$ bounds the total mass of these exceptions by $O(k^C H^{-0.045})$. Every other start drops below $H$ by $100(k+2)$. Thus $R_b\ge H$ forces a short $b$ outside this exception.

When $b-a\ge p$, only the first window is needed, and its net log change is nonnegative since $x_a$ is the minimum through $b$. The same counting using the first-window cost alone gives $O(k^C2^{-\delta p})$. This uses just $p,\lfloor r\rfloor$ and the odd count. There is no upper bound needed on $u$ in this case.

## 3. Paying for a climb and the following drop

We can also use the first window alone whenever $x_{a+p}\ge x_a$. Otherwise assume $b-a<p$ and put $q=r-\log x_{a+p}>0$. In order, the three log changes are
$$
 c,\quad -(c+q),\quad \log x_d-r+q\ \ge\ c+q,
$$
where the last inequality uses $x_d>L\ge x_b$. Hence
$$
 C_a\ge\delta p-\theta q+\frac{\kappa(2c+q)^2}{p},
 \qquad
 C_b-c\ge\delta p-c+\frac{\kappa(2c+2q)^2}{p}.
 \tag{6}
$$
These inequalities price the common middle segment with its actual sign. They do not multiply two overlapping probabilities.

For $0<w<1$ and $s\ge0$, bound the maximum from below by the weighted mean with weight $w$ on the first term. Then for $x=c/p$, $y=q/p$,
$$
 \max(C_a,C_b-c)+s q \ge
 p\left[0.05-\big((1-w)x+(0.489w-s)y\big)
       +1.14\big(w(2x+y)^2+(1-w)(2x+2y)^2\big)\right].
 \tag{7}
$$
Set $A=4$, $B=4-2w$, $D=4-3w$, $e=1-w$, $f=0.489w-s$. Completing squares, the linear expression minus the quadratic on the right is at most
$$
 \frac{D e^2+A f^2-2Bef}{4\cdot1.14(AD-B^2)}.
$$
The denominator is positive. Two exact bounds suffice.

| $w$ | $s$ | Maximum loss | Consequence |
|---|---:|---:|---|
| $3/5$ | $0$ | $244489/27360000<0.009$ | $\max(C_a,C_b-c)>(0.041+\eta)p$ |
| $5/8$ | $0.042$ | $29417/3800000<0.008$ | $\max(C_a,C_b-c)>0.042(p-q)+\eta p$ |

Here one may take $\eta=0.00005$. For (2), $r-q\ge h$ and $p>r-1$, so $p-q>h-1$. In both rows the factor $2^{-\eta p}$ absorbs all polynomial losses since $p\ge h\ge k/4$. This proves (2) and the assertion of (1) at $t=1/H$ for the critical range.

## 4. All thresholds

The bounds also apply at the endpoint $H=X$ to count **distinct** late exit values. Indeed choose one start per distinct value and charge it weight $1/X$. All the estimates of §§2–3 hold, since each start weighs at most $1/X$ and each selected exit also weighs at most $1/H$. Thus at most $O(X^{1-0.041})$ exit values occur. For $t\le1/X$ their contribution is $O(t X^{1-0.041})=O(t^{0.041})$.

For larger $t$, choose a dyadic $H$ with $1/(2t)<H\le1/t$. If $H=1$ the bound is trivial. For $H<X^{1/4}$ use [the first-minimum estimate (1)](minimum-tail.md) with $\epsilon=0.005$. Minima at least $H$ cost $O(H^{-0.045})$. The smaller unit minima have at most $O(H^{1-\delta})$ distinct possible values by [the finite list bound](minimum-tail.md#1-localizing-the-minimum-at-a-computable-list), each accounting for at most $t$ in the present test. The remaining multiples of 3 cost $O(H/X)$ by the same argument there. This proves (1).

**Implication and limit.** In particular $\sum_y\lambda(y)^s$ is uniformly bounded for $s>0.959$ by summing over dyadic mass intervals. On one unbounded sequence, a vanishing maximum $\max_y\lambda(y)$ would imply a vanishing total by (1), giving `noDivergentOrbit` by the [formal late criterion](../research/late.md). Controlling every maximum is still necessary. The overlapping windows pay for a high excursion followed by a drop. They do not force a low fixed minimum to have a bounded forward path.

## 5. Exact diagnostics

Run `python -B inverse/overlap_tail.py --check`. The [data](overlap_tail.json) verify the constants in (3) by rational intervals for logarithms and both completed squares. The script counts clocks and the two signed variations by integer cross-multiplication. An example is $X=16384$, $L=3X$, $H=X$, $x=17246$, with
$$
 (a,b,a+p,d)=(1,8,15,22),\qquad
 (x_a,x_b,x_{a+p},x_d)=(8623,16372,3455,59048).
$$
At the smaller threshold $H=8192$ with $X=16384$ there are 8,388,608 cells. The fourth column counts addresses with a drop on the first window and an upward second window. The last column counts cells at exit probabilities at most $1/H$.

| Odd shift and cap | Late cells | Largest single exit | Two windows needed | Light cells |
|---|---:|---:|---:|---:|
| $+1$, $3X$ | 350,896 | 83,937 | 10 | 15,849 |
| $+1$, $64X$ | 112,990 | 22,016 | 0 | 14,848 |
| $+1$, $3X$, terminal 5 | 4,980,596 | 4,629,700 | 10 | 15,849 |
| $+1$, $3X$, terminal 3 | 350,896 | 83,937 | 10 | 15,849 |
| $-1$, $3X$ | 408,882 | 118,191 | 13 | 15,360 |
| $+5$, $3X$ | 316,830 | 35,840 | 20 | 11,427 |

For the terminal at 5, 5,126 addresses that drop on the first window also have endpoint below the second starting state. This violates the cap-exit inequality used in (6). The example shows why the light total alone can miss a dominant low exit. The signed and shifted maps are checks on the finite clock accounting. The estimates above only assert results for the genuine positive shortcut.

**Context.** Mali's local query “Collatz parity vector entropy biased Bernoulli residue classes odd modulus Fourier concentration” located prior work on parity vectors. The elementary input is the parity bijection used in [classical stopping-time work](https://doi.org/10.4064/aa-30-3-241-252). Character estimates enter only at the much smaller $H$ in §4 through [the minimum estimate](minimum-tail.md). No independence of low binary bits and high residue classes has been assumed.
