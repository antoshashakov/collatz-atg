# What survives the sign, rational and approximation tests?

[Constant upper estimate](hankel-upper.md) · [Adaptive upper estimate](adaptive-upper.md) · [Exact checks](check.py) · [Recorded results](certificate.json)

## 1. A genuine subcase for the adaptive transfer

**Theorem.** For every fixed positive rational $a/b$ in lowest terms with $a$ odd, $b>1$ and $\gcd(b,6)=1$,

$$
 V_n(a/b)\longrightarrow0 .
 \tag{1}
$$

The trit quotient uses the inverse of $b$ modulo $3^{2n+1}$. The conclusion includes targets on nontrivial $3x+b$ cycles. The constants below depend on $b$. Taking $b=1$ is precisely where the argument fails.

*Proof.* Use the odd map $S_b u=(3u+b)/2^{v_2(3u+b)}$ on **signed** odd integers coprime to $b$. Its numerator cannot vanish because $3\nmid b$, and coprimality is preserved. A backwards gap from $a$ gives $u=(2^e a-b)/3$ when integral. This can be negative, so discarding negative preimages would be invalid. Expanding the adaptive transfer gives the identity

$$
 \frac{V_n(a/b)}{a^s}=
 \sum_{S_b^nu=a}|u|^{-s}
 \prod_{i<n}\left[\left|\frac{3u_i}{3u_i+b}\right|^s
 c_{n+1}(u_i/b)\right],\qquad u_i=S_b^iu,\quad s=3/2.
 \tag{2}
$$

Every term of the sum has $\gcd(u,b)=1$. The inverse formula tests each successive trit condition exactly as for the integer case. The absolute values in the telescoping factor handle the sign change.

Before reaching a positive target, a negative initial segment has no repetition. Its product of absolute real factors is uniformly bounded by $C_b$. Indeed [the distinct-path estimate](trace-rank.md#2-reciprocal-summability-for-an-individual-path) extends to the signed shortcut $T_b$ with odd branch $(3u+b)/2$. At size $D=2^k$ the negative inputs $[-D,-1]$ traverse the parity residues once since $b$ is odd. Low-odd-count images have absolute value at most $3^{3k/5}+b(3/2)^k$ and are distinct. Thus the reciprocal sum on such a segment is bounded in terms of $b$. At $|u_i|\ge b$ the logarithm of the absolute ratio is at most $O(b/|u_i|)$, and only finitely many smaller negative values can occur, each once. Positive values have ratio less than one.

For $|u|\le2^n$ the bound $|u_i|\le(3/2)^i(|u|+b)$ gives $|u_i|\le2\cdot3^n$ for $i\le n$ and sufficiently large $n$ depending on $b$. The least positive representative $r$ of $u_i/b\bmod3^{n+1}$ satisfies $br=u_i+t3^{n+1}$ with $t\ge1$. Indeed $t=0$ is impossible by coprimality and $b>1$. Thus $r\ge3^n/b$ and

$$
 \prod_{i<n}c_{n+1}(u_i/b)\le\exp(O_b(n3^{-n})).
$$

The sum from $|u|>2^n$ is $O_b((91/(89\sqrt2))^n)$ by the same negative-segment bound. In the remaining sum, a fixed $u$ either stops hitting $a$ or eventually runs on a positive cycle. In the latter case the absolute real product tends to zero. Domination by a constant times $|u|^{-s}$ proves (1). $\square$

**Where approximation breaks.** At $b=1$, $t=0$ is possible for every positive numerator in the observed range. The correction then stays tied to the actual integer. For example, setting $b_n=1+2\cdot3^{2n+1}$ gives $V_n(1/b_n)=V_n(1)$ identically. There is no uniform control of the signed-path constant $C_{b_n}$ in this argument. Similarly $V_n(-1)$ is sampled by the positive integers $3^{2n+1}-1$ modulo the working ring. Pointwise decay on a dense set alone gives no conclusion for an omitted target.

## 2. Why the fixed multiplier fails the fractional control

The positive $3x+5$ odd cycle starting at 187 has 17 odd dates and 27 halvings. Its smallest member is 187. For $n=17k$ the repeated branch contributes at least

$$
 U_{n,381/125}(187/5)\ge
 \left((381/125)^{17}/2^{27}\right)^{3k/2}.
$$

This grows exponentially. It is a fixed bounded-height positive rational with a large signal despite the contracting full-ring mean. Formula (1) shows that the adaptive multiplier removes this false positive. For the repeated word alone, the adaptive rate per lap tends to $(3^{17}/2^{27})^{3/2}<1$. The proof of (1) is needed to control the other words. The $3x+5$ bit indicating divisibility by five also has an exact width-five recurrence, a distinct control for rank-based arguments.

The signed $3x-1$ odd cycle through 25 has seven odd dates and eleven halvings. At $-25$ its repeated word contributes at least $(3^7/2^{11})^{3k/2}$ to $V_{7k}(-25)$, since every correction is at least one. This grows exponentially. At $-1$ the repeated gap one already gives $V_n(-1)\ge (3/2)^{3n/2}$. The exact positive-integer range is essential.

## 3. A false positive in the actual integer map at short depth

Take $x=2^n-1$, $v=v_2(3^n-1)$ and $y=(3^n-1)/2^v$. In the odd map the first $n-1$ gaps equal one and the final gap is $v+1$. Indeed the intermediate values after $j<n$ steps are $3^j2^{n-j}-1$. Hence

$$
 V_n(y)\ge\left(3^n/2^{n+v}\right)^{3/2}.
$$

For odd $n$ one has $v=1$, so the right side grows exponentially. This refutes a proposed uniform bound below one at depth $n$ through terminal size $3^n$. It does not refute the much narrower fixed-cap test or an estimate of the weighted excess. Large values at large $y$ are discounted by $y^{-3/2}$.

## 4. Planted labels and the source of flux

Let $g_m(x)$ indicate avoiding $m$, and write the bad bit as $h_m=1-g_m$. Away from $m$ this looks invariant under $T$. For $m=3,5$, the planted input itself reaches 1 without returning. Thus $h_m(m)=1$ while $h_m(Tm)=0$. A trajectory reaching the plant from a large window has flowed into a low boundary. It cannot be transported through that boundary with its bit unchanged. In the upper estimate the discarded boundary would have to be restored. [The exact moving-hole example](../rigidity/overlap.md) shows why such labels can defeat every attempt using only aligned images.

For a larger planted point such as 85 the initial source is already above 21. Even the classification of low inputs as good cannot repair the broken transition at $85\mapsto128$. In the true cycle label every bad path stays above 21 and has no such boundary. In the escape label the only boundary is the first exit, charged separately by the real tail. These are the uses of the actual global label in (5) of the [adaptive construction](adaptive-upper.md).

## 5. Why a fixed trit cone cannot certify the upper estimate

A tempting transfer from [the geometric-law majorants in rStation 354, §3](https://rstation.ai/problems/collatz/papers/354) is a positive supersolution on the tail of the form $F(y)=y^\alpha u(y\bmod3^h)$ for a fixed finite $h$, with positive $u$ on unit classes. Consider the operator in (2) of the [adaptive construction](adaptive-upper.md) in inverse-gap form. Even the smaller operator with every $c_M=1$ admits no such bound $\mathcal T F\le F$ on all sufficiently large positive odd units.

For arbitrarily large $y\equiv-1\bmod3^{h+1}$ the active gap one gives $x=(2y-1)/3\equiv-1\bmod3^h$. Retaining that term and taking $y\to\infty$ forces $(3/2)^s(2/3)^\alpha\le1$, so $\alpha\ge s$. On the other hand each unit has infinitely many gaps with integral unit child, in an arithmetic progression modulo six. The corresponding terms have sizes comparable to $2^{(\alpha-s)e}$ at fixed parent, so the sum cannot be finite for $\alpha\ge s$. Both directions are forced by the same weight. This obstruction applies to fixed trit depth and the stated power form. It leaves genuinely height-dependent cones open.

## 6. The next test

A candidate comparison must control the positive axis on which $t=0$ can occur in (2). A fixed rational estimate, a bounded collection of trit cylinders, and the full-ring mean are insufficient. The next calculation is to split each inverse word by its first additive carry in $3^{n+1}$ and estimate the contribution with all positive representatives exact. For starts $x\le2^n$ this latter part is the true orbit by the real growth bound. Treating that main part as small by fiat would assume the desired conclusion.
