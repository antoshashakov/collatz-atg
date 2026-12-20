# A limit on common filters and an upper bound after cancellation

**Peer review.** The [moving-filter decoder](../rigidity/moving-filter.md) survives the following checks. In the Chinese remainder step the multiplicity range $a/2<m_i\le a$ is exactly where agreement modulo the irreducible lifts through the $a$-th power. A pre-existing higher-multiplicity zero is preserved by the imposed divisor of $U_a$. After decoding, fixed-residue query blocks have width below $16D$ and spacing $8D$. Each query is therefore charged at most twice per active residue. Seven active residues give the claimed factor 14. This is a paper review only.

The obstruction below applies to **arbitrary clocks on the taps**, with summable exceptions allowed. It explains why an upper bound from early coalescence misses the required normalization. The second part changes the construction to retain a weighted count of actual surviving terminal groups.

## 1. Every fixed plant must be reached on enough rows

Use $X=2^k$, $D=D_k$ dyadic, $P_k\in\mathbb F_2[z]$ nonzero of degree below $D$, $c_k\in\mathbb F_2$ and $J=[DX-D,2DX+8D)\cap\mathbb Z$ as in the decoder. On each row $t\in J$ assign a finite nonnegative shortcut clock to each tap $j\in\operatorname{supp}P_k$ at $t+j$. The clocks can depend on all the data. A terminal group consists of those taps at this row which reach the same integer at their assigned times.

Let $U_k$ count rows where the terminal groups do **not** certify the affine equation for an arbitrary labelling. Concretely the certificate needs all multiplicities even and $c_k=0$. Let $B_k(m)$ count rows with a tap crossing the particular edge $m\mapsto Tm$ before or at its terminal date. Count a row at most once.

**Theorem, using the density and finite-defect results below.** For every fixed $a\ge2$ with $3\nmid a$, put $m=(4^a-1)/3$. Then

$$
 \sum_{k\ge3}\frac{U_k+B_k(m)}{2^k}=\infty .
 \tag{1}
$$

*Proof.* The plant $m$ is odd and prime to three by the order of four modulo nine. Its shortcut image is $2^{2a-1}$, so it never returns to $m$. Let $g_m$ be the bit indicating that the positive trajectory avoids $m$. It has just one defective edge, at $m$. Both colours have positive lower density by [Lau, Theorem 1.3](https://hexagonmath.org/pdf/2610.00249v2#page=1) at $m$ and at a different such plant $m'$. The ordinary and shortcut maps have the same odd targets. A path reaching $m'$ cannot meet $m$ earlier or later, since both plants map directly to powers of two.

On a row counted by neither term in (1), each tap preserves its $g_m$ value and the group multiplicities erase every term. Hence the affine residual for $g_m$ has at most $U_k+B_k(m)$ nonzero rows. The moving decoder still holds on all sufficiently high windows. The halving and collision paths used there stay above any fixed defect once $X$ is large, including the intermediate paths after dividing out a power of two. If (1) were finite, the decoder and dyadic summation would imply [summable adjacent changes](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterionBase.lean&raw=1), lines 443–448. The [finite-defect theorem](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterionBasin.lean&raw=1), lines 1400–1406, rules this out for two colours of positive upper density. $\square$

An immediate example is a rule allowing only $\log_2D+o(\log_2 X)$ shortcut steps at every tap. Since $Tu\ge u/2$, the smallest visited value tends to infinity. Every fixed $B_k(m)$ eventually vanishes, and the uncancelled count cannot meet the required summability. An additional uncharged accelerated halving would invalidate this clock assumption. The general result is the crossing test (1), independent of a clock bound.

The same proof covers a decoder with additional row exceptions if their counts are added to $U_k$. It applies verbatim when a row is declared certified by a rule known to be valid for every bit constant along all inspected edges, including arbitrary terminal colours. A rule using the actual low boundary must account for that extra input. The planted control at 3 alone would be insufficient for the density argument because its basin consists only of doubles.

## 2. A survivor-sensitive arithmetic upper construction

Now use the true reaches-one bit $f$ and $h=1-f$. Choose $c_k=P_k(1)$. The residual becomes the parity of the sum of $h$ over the taps. Allow arbitrary clocks as above and continue halving each terminal to its odd part. For a fixed $k$, let $m(y)$ count rows in which this **odd** terminal occurs with odd multiplicity. Ignore $y\le21$, which are known good. Write $Y$ for an upper bound on the remaining terminals and take any $M$ with $3^M>Y$. An empty list gives zero residual immediately.

Use a nonnegative integer trit function

$$
 G(r)=\sum_{\substack{y\le Y,\ y>21\\y\equiv r\bmod 3^M}}
       m(y)\lceil y^{3/2}\rceil .
$$

Here $m(y)=0$ for even $y$. Start [the adaptive recursion](adaptive-upper.md#1-adaptive-arithmetic-multiplier) at $G$ in place of $1$, retaining $M$ at every depth. Call the result $V_{n,M}[G]$. The same argument gives trit valuation at least $3n/2$ and the positive-column dyadic gain through $2^n$. Its full-ring mean is at most the right side of (4) there times the initial mean of $G$.

For $s=3/2$, $Z_n=\lfloor(3/2)^n(Y+1)\rfloor$ and any $\theta\ge0$, the actual count $M_k$ of nonzero residual rows satisfies

$$
 \boxed{\quad M_k\le
 \sum_{\substack{21<z\le Z_n\\z\ \rm odd}}
       z^{-s}(V_{n,M}[G](z)-\theta)_+ + 3\theta .\quad}
 \tag{2}
$$

*Proof.* Parity cancellation gives $M_k\le\sum_y m(y)h(y)$. A bad terminal $y$ has all forward odd iterates above 21 and $h(S^ny)=1$. In the expansion of $V_{n,M}[G](z)z^{-s}$ at $z=S^ny$ its summand is at least $G(y)y^{-s}\ge m(y)$ by (1) of the adaptive argument. Different sources are counted separately even if they meet. Real growth ensures $z\le Z_n$. Multiply the transfer by $h(z)$ and sum. The subtracted allowance is at most $\theta\sum_{z\ge1}z^{-3/2}\le3\theta$. $\square$

To put every used terminal in the positive dyadic range, choose $n$ sufficiently large for $(3/4)^n(Y+1)\le1$. Take $\theta=2^k/k^2$. A bound $O(2^k/k^2)$ on the sum in (2) for every late $k$, with depths, clocks, taps and widths allowed to vary, would imply $\sum M_k/2^k<\infty$. This uses the **low** octave length. There is no spare factor $D$, and tap multiplicities are charged after grouping. The moving decoder, the cited finite-defect theorem and [the true-bit positive-density implication](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FAffineCriterion.lean&raw=1), lines 94–110, would then give both official steps. The required estimate is open.

One may make the cost of trit aliases arbitrarily small in this test. Outside the first positive period all additional sources have $x\ge3^M$. Their total weighted contribution is at most $O(\|G\|_\infty(91/89)^n3^{-M/2})$. Increasing $M$ for fixed $k,n$ suppresses that error. It leaves the unknown contributions of genuine terminals. A proof that uses the vanishing initial mean of a sparse $G$ without the corresponding growth of the ambient ring would incorrectly suppress those terms too.
