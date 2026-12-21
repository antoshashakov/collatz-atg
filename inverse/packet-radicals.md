# An obstruction to sharing primes across growing Collatz blocks

**Paper result for boundedness.** Four successive long blocks cannot all reuse one sufficiently large prime in their shifted affine constants if the initial integer is small. Individual constants may have large radical. In §1 there are exponentially many candidate words, realized by positive integers and compatible with strict growth on every shortcut prefix. Every realizing start has at least $0.30m$ bits for large $m$. In particular no fixed start can follow such prefixes at unbounded scales.

The argument uses **joint** truncated counting on a product of marked lines. We also obtain an upper on how often the affine constants for suffixes can be supported on any prescribed small set of primes. The missing inference for general boundedness is in §6.

[Integer checks](packet_radicals.py) · [Certificate](packet_radicals.json) · [Block report](handoffs/packet-radicals.json) · [Suffix report](handoffs/suffix-radicals.json)

## 1. A concrete family ruled out

Use the shortcut $T(x)=x/2$ for even $x$ and $(3x+1)/2$ for odd $x$. All logarithms are binary. A word $w$ records the parities of the inputs, in time order. Write $p_j$ for its number of ones before date $j$ and define the affine constant
$$
 B(w)=\sum_{\substack{0\le j<d\\w_j=1}}2^j3^{n-1-p_j},
 \qquad 2^d T^d x=3^n x+B(w),
$$
where $d$ is its length, $n$ its number of ones, and $x$ realizes the word.

Put
$$
 P=729=3^6,\quad Q=512=2^9,\quad
 \alpha=\log(P/Q)=0.5097750043\ldots,\quad
 z(x)=217x+817 .
$$
A block of size $s$ is any word of length $9s$ and weight $6s$. Its shifted constant is
$$
 C(w)=217B(w)+817(Q^s-P^s),\qquad
 Q^s z(T^{9s}x)=P^s z(x)+C(w).                                     \tag{1}
$$
In the following test use only blocks satisfying
$$
 3^{p_j}\ge 2^{j-1}\quad(1\le j\le9s),\qquad v_3(C(w))=1 .          \tag{2}
$$
The prefix condition is measured from the start of each block. The valuation condition excludes zero.

Take $m$ large and integral. Test a preliminary block of size $m$ and four subsequent blocks of sizes
$$
 s_1=m,\quad s_2=m+\lfloor m^{1/4}\rfloor,\quad
 s_3=m+\lfloor m^{1/2}\rfloor,\quad s_4=m+\lfloor m^{3/4}\rfloor .
$$
All five must satisfy (2). For the **last four** constants $C_i$ impose the single condition
$$
 M=\gcd(|C_1|,|C_2|,|C_3|,|C_4|)\ge2^{0.95m}.                     \tag{3}
$$
A single prime suffices.

**Theorem.** Every positive starting integer $a$ realizing the five blocks satisfies
$$
 \boxed{\displaystyle
 \log(a+1)\ \ge\ 3\log M-\alpha\Bigl(m+\sum_i s_i\Bigr)-o(m)
       \ >\ 0.30m
 }                                                                  \tag{4}
$$
in the sense that the first inequality holds with a uniform $o(m)$ loss and the resulting lower bound exceeds $0.30m$ for all large $m$. The proof in §3 permits $C_i$ of either sign and imposes no list of allowed subwords.

This is a bound on a **single integer**. For an arbitrary occurrence starting later on a trajectory the bound is on the integer at that later date. If one could force these five blocks from a fixed start at arbitrarily large scales on every escaping orbit, the boundedness step would follow immediately. We have no such forcing theorem. The form of the obstruction applicable with different block counts and different shifts is (7) below.

## 2. The family is nonempty at every large scale

Here is one construction. A tile is one of three specified words of length nine and weight six.

| Digit $b$ | Word | $B$ |
|---|---|---:|
| $-1$ | 111110100 | 697 |
| $0$ | 111011100 | 817 |
| $1$ | 111101001 | 937 |

The three constants form an arithmetic progression. Since $P-Q=217$, (1) for a tile becomes
$$
 Q z'=P z+26040 b.
$$
For a block of $s$ tiles its constant is therefore
$$
 C=26040\sum_{j<s}P^{s-1-j}Q^j b_j .                               \tag{5}
$$
A nonzero last digit ensures $v_3(C)=1$. The prefix bound follows by checking each tile and using $P>Q$.

Choose any prime $p$ in $[2^{0.95m},2^{0.96m}]$. Such a prime exists for large $m$ by Bertrand's postulate. Among the $2^m$ binary vectors of length $m$, at least $2^m/p$ give the same sum in (5) modulo $p$ before the factor 26040. Subtract a fixed vector in this class from each of the others. This gives at least $2^m/p-1$ distinct nonzero signed vectors with sum divisible by $p$. Their integer sums are nonzero by the least binary valuation at the first nonzero digit. Move any terminal zeroes to the front. This changes the sum by a power of $Q/P$ and hence preserves divisibility by $p$ because $p>3$. At most $m$ vectors can give any one result. Pad the front with additional zeroes to reach any required $s_i$. Thus there are at least $(2^{0.04m}-1)/m$ choices for **each** of the four blocks, independently. Take any preliminary tile block starting in digit $-1$ and ending with either nonzero digit.

For these examples $3^{p_j}>2^j$ at every positive prefix of the **entire** word. The first tile has strict excess on every prefix, and the minimum excess factor in any later tile is at least $3^5/2^8$, with $P/Q$ times this greater than 1. Thus pure growth is exponential in the number of tiles and the strict count test in [the record upper](record-upper.md) holds throughout. By the binary parity bijection every word has positive lifts. Equivalently solve $3^n a+B\equiv0\bmod 2^d$ for the unique residue, whose parities follow by successive reduction modulo two. The examples give neither a fixed start as $m$ varies nor an infinite integer trajectory of the stated shape.

## 3. Where the gain from a shared prime enters

Use the [joint radical inequality (5) of the window argument](radical-windows.md#2-which-external-estimate-is-used), from [OpenAI, truncated Vojta, Theorem A](https://github.com/openai/math/blob/d8a83e95f278/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L212-L250). See [the solution theorem](https://github.com/openai/math/blob/d8a83e95f278/lean/OAI/NumberTheory/Vojta/Main.lean#L40-L61) and [the independent checks](https://math.mit.edu/~drew/vojta/). These sources concern the external theorem. The Collatz deductions here are on paper.

Write $R(n)$ for the product of the distinct primes above 3 dividing $|n|$. Consider a fixed number $h$ of successive identities
$$
 2^{d_i} z_{i+1}=3^{n_i} z_i+C_i,\qquad
 y_i=\frac{2^{d_i}z_{i+1}}{3^{n_i}z_i}\quad (0\le i<h).
$$
Here $d_i,n_i$ are nonnegative integers, $z_i$ are positive integers and $C_i\ne0$. Put $g_i=\gcd(2^{d_i}z_{i+1},3^{n_i}z_i)$ and let $R_{\rm new}$ count only primes above 3 dividing some $C_i$ and **none** of the $z_i$, each once. We have
$$
 G:=\frac{\prod_{i=0}^h z_i}
          {R(\prod_{i=0}^h z_i)\prod_{i<h}g_i}\ge1 .
$$
In fact the denominator divides the numerator. For $p>3$ with endpoint valuations $v_i$, the sum of $\min(v_i,v_{i+1})$ on the edges is at most $\sum_i v_i-\max_i v_i$ by orienting the path away from a maximum. For $p=2$ charge each $g_i$ to $z_i$, and for $p=3$ to $z_{i+1}$.

If each height and all $z_i$ have logarithm $O(L)$, then on any sequence of such data avoiding the exceptional polynomials of the joint estimate,
$$
 \log R_{\rm new}\ \ge\
 \max\left(\sum_i d_i-\log z_0,\ \gamma\sum_i n_i-\log z_h\right)
       +\log G-o(L),\qquad \gamma=\log 3.                            \tag{6}
$$
Indeed the product of the reduced heights is at least $\prod_i(2^{d_i}z_{i+1}/g_i)$ and also at least $\prod_i(3^{n_i}z_i/g_i)$. The joint radical is at most $6 R(\prod z_i)R_{\rm new}$. Apply (5) there for each fixed positive error coefficient and let that coefficient tend to zero in the resulting asymptotic inequality.

A sufficient exception test requires only the trit valuations. Put $k_i=n_i+v_3(z_i)-v_3(z_{i+1})$. Assume $|u\cdot k|\to\infty$ for each fixed $0\ne u\in\mathbb Z^h$. In any fixed nonzero polynomial in the $y_i$, distinct monomials including their coefficients then have distinct ternary valuations eventually. Hence the sum is nonzero. This argument avoids the exceptional equation for every fixed error coefficient. For a fixed positive margin of failure of (6), a bounded-coefficient affine relation on $k$ is necessary, obtained by equating the valuations of two terms of that one equation.

In particular, one obtains the following **upper on repeated primes** including multiplicities and primes shared with the endpoints,
$$
 \boxed{\displaystyle
 \log\frac{\prod_i |C_i|}{R_{\rm new}}
 \le \log z_0+\sum_i(\log|C_i|-d_i)-\log G+o(L).}                    \tag{7}
$$

For the five blocks in §1, let $z_0$ be the value of $z$ after the preliminary block. Equation (2) ensures $v_3(z_i)=1$ at all five endpoints by (1). Thus $k_i=6s_{i+1}$ with the indexing of (6). Every nonzero fixed combination grows in absolute value, first using the coefficient of $m$, then the largest surviving fractional power. The rounding costs only $O_u(1)$.

The prefix bound in (2) gives $B/P^s\le 6s$ by summing the affine increments. Therefore $|C|\ll (1+s)P^s$ and $\log z_0\le\log(a+1)+\alpha m+O(\log m)$. We may assume $\log(a+1)=O(m)$ since $\log M=O(m)$, so (7) applies at scale $L=m$. The left side is at least $3\log M$, since all four constants are multiples of $M$ and each prime is counted at most once. The sum on the right is at most $\alpha\sum s_i+O(\log m)$. This proves (4), using $3\cdot0.95-5\alpha=0.30112497\ldots>0.30$.

A common prime of exponent one gives no guaranteed saving in any individual unshifted radical estimate applied separately to those constants. Multiplying all four affine identities into a single identity preserves the common divisor but need not preserve any power larger than the first. It is the joint count, with the endpoint gcd cancellation, which gives three copies of the saving here.

## 4. General packets and actual growth rates

Use odd acceleration $x_i=S^i a$, $Sx=(3x+1)/2^{e(x)}$ on positive odds, $e(x)=v_2(3x+1)$, and $E_j=\sum_{i<j}e(x_i)$. The ordinary positive block constants are
$$
 D_{s,t}=2^{E_t-E_s}x_t-3^{t-s}x_s
       =\sum_{i=s}^{t-1}2^{E_i-E_s}3^{t-1-i}.                       \tag{8}
$$
They are prime to six by the first and last terms. The same shifted construction as (1) takes $z_i=b x_i+c$ and replaces $D_{s,t}$ by $bD_{s,t}+c(2^{E_t-E_s}-3^{t-s})$ for any fixed integers $b>0,c$. The hypotheses on positivity, nonzero differences and valuations in §3 must be checked anew.

Take a simple path through odd time $N$ with $\log a=O(N)$. Then $E_N=O(N)$ by [the elementary path bound](critical-origin.md#2-why-the-extra-product-is-affordable). Take a fixed number $h$ of successive blocks partitioning $N$ odd steps. For the unshifted version and an odd start prime to three the $k_i$ are just the block lengths in odd steps. In particular there are partitions into nearly equal lengths avoiding every fixed relation. For $h\ge2$ take $q=\lfloor N/h\rfloor$, the first $h-1$ lengths $q+\lfloor q^{j/h}\rfloor$ for $1\le j<h$, and the last length given by subtraction. For a fixed nonzero coefficient vector the term in $q$ dominates unless its coefficients sum to zero. In the latter case some difference from the last coefficient is nonzero and the largest corresponding fractional power dominates. At a start divisible by three one may first move one odd step or check the actual $k_i$.

Let $s_i,t_i$ denote the endpoints of these blocks. For $m_i=\min_{s_i\le j\le t_i}x_j$,
$$
 D_{s_i,t_i}
   =2^{E_{t_i}-E_{s_i}} x_{t_i}
      \left(1-\prod_{s_i\le j<t_i}\frac{3x_j}{3x_j+1}\right)
   \le 2^{E_{t_i}-E_{s_i}}x_{t_i}\frac{N}{3m_i}.
$$
Substitute in (7) and telescope the heights. This gives
$$
 \log\frac{\prod_i D_{s_i,t_i}}{R_{\rm new}}
 \le \log x_N+\sum_i\log\frac{x_{s_i}}{m_i}+o(N).
 \tag{9}
$$
Thus on a fixed escaping path with $\log x_j=\lambda j+o(j)$, $\lambda\ge0$, the total loss to powers, coincidences and endpoint primes is at most $\lambda N+o(N)$. Each dip term is $o(N)$ uniformly by splitting off the finitely many early dates and using the rate estimate afterwards. In particular when the rate is zero the offsets are almost square-free and almost disjoint in the precise logarithmic sense of (9). Without a rate, (6) still gives
$$
 \log R_{\rm new}\ge E_N-\log a-o(N).
$$
This controls a selected decomposition into packets. It need not hold for an arbitrary equal-length decomposition where the valuation argument fails.

## 5. How many suffixes can have small radical?

There is a separate, stronger estimate for a collection of offsets with a **common terminal point**. It needs no irregular lengths and allows an adversary to designate a set of primes in advance.

Let the odd trajectory have $N$ steps, with $\log a+E_N\le C N$. Fix any set $\mathcal P$ of primes of total logarithmic weight at most $CN$. At each $s<N$ let $r_s$ be the product of the distinct primes dividing $D_{s,N}$ outside $\mathcal P$ and outside the prime divisors of $6x_s x_N$. For every fixed $\epsilon>0$,
$$
 \boxed{\displaystyle
 \#\{s<N:\ \log r_s<\gamma(N-s)-\epsilon N\}\ll_{C,\epsilon}1.}     \tag{10}
$$
In particular, the right side does not grow with the clock. The companion estimate with common start $0$ has $\log r'_t\ge E_t-\epsilon N$ for all but $O_{C,\epsilon}(1)$ indices $1\le t\le N$, with $D_{0,t},6x_0x_t$ in the definition of $r'_t$.

**Proof.** Choose $h$ indices $s_i$ alleged to fail (10). For the ratios
$$
 Y_i=\frac{2^{E_N-E_{s_i}}x_N}{3^{N-s_i}x_{s_i}}
$$
use the product of the reduced denominator heights in the joint estimate. The gcd bound in §3 still holds on this star. At a prime above 3 orient the edges away from a vertex with maximum valuation. At 2 all states are odd, and at 3 the common terminal state is prime to three. The joint radical is at most the radical of $6x_N\prod_i x_{s_i}$ times $2^{CN}\prod_i r_{s_i}$. Thus away from the exceptional equation, for any fixed $\eta>0$,
$$
 \sum_i\log r_{s_i}
 \ \ge\ \gamma\sum_i(N-s_i) -\log x_N-CN
             -\eta O_C(hN)-O_{h,\eta}(1).                          \tag{11}
$$
All reduced heights are at most $2^{O_C(N)}$ since $Sx\le2x$. Take $h$ sufficiently large in terms of $C,\epsilon$ and then $\eta$ sufficiently small. Equation (11) contradicts the assumed failures for large $N$.

The normalized values $2^{E_s}x_s/3^s$ strictly increase by (8). Thus distinct indices give distinct ratios. If there were at least $h(d+1)$ failures, with $d$ the maximum individual degree of the exception polynomial, choose $h$ disjoint sets of $d+1$ failing indices. Interpolation on the resulting grid forces that polynomial to vanish identically, a contradiction. This proves (10). For the companion estimate use the reduced numerator heights on the opposite star. Each final vertex is prime to three and the cost of the common start is $\log a$, just once.

### 5.1. A larger bound on the total prime weight required

Fix $\delta>0$. For **any** $m$ chosen indices with $N-s\ge\delta N$, for all sufficiently large $m$ the primes dividing at least one of the $r_s$ have total logarithmic weight
$$
 \boxed{\displaystyle \gg_{C,\delta} N\sqrt m.}                    \tag{12}
$$
Consequently at most $O_{C,\delta}(1+K^2)$ of these long suffixes can have all their remaining prime factors at most $KN$, for $K\ge1$. In particular the number with remaining prime factors at most $N^{3/2-\sigma}$ is $O_{C,\delta}(1+N^{1-2\sigma})$ for each fixed $0<\sigma<1/2$. This cost applies even if $\mathcal P$ has been selected to capture as much of the support as possible under the stated budget.

To see this, discard the bounded number of failures in (10) with $\epsilon=\gamma\delta/2$. Each remaining logarithmic radical is at least $cN$ with $c=\gamma\delta/2$. For $s<t<N$ the identity
$$
 D_{s,N}=2^{E_t-E_s}D_{t,N}+3^{N-t}D_{s,t}
$$
and coprimality to six give
$$
 \gcd(D_{s,N},D_{t,N})\mid D_{s,t},\qquad
 \log D_{s,t}\le(1+\gamma)(E_t-E_s).
$$
The last inequality follows by summing the terms in (8) and using $t-s\le E_t-E_s$.

Order the retained indices by $E_s$. For $k=\lfloor c_1\sqrt m\rfloor$ with small fixed $c_1>0$, group successive indices into disjoint groups of size $k$. There are $\gg m/k$ such groups. Their clock spans sum to at most $CN$, so some group has span $O_C(Nk/m)$. Its total prime weight, counting each prime only once, is at least the sum of the individual weights minus the sum of pairwise gcd weights. This lower bound is
$$
 cNk-O_C(Nk^3/m)\gg_{C,\delta} N\sqrt m
$$
by choosing $c_1$ small enough. This proves (12). The smoothness bounds follow from the elementary estimate $\sum_{p\le X}\log p\ll X$ by bounding the primes in $(j,2j]$ through $\binom{2j}{j}$ and summing on dyadic intervals.

The same proof applies to the common-start case on $t\ge\delta N$. Use $E_t\ge t$ and $\gcd(D_{0,s},D_{0,t})\mid D_{s,t}$ instead.

## 6. Consequence at a high cap and the precise gap

Take the overlapping cells and split of [the record-cap estimates (4)–(6)](../research/record-cap.md#2-splitting-one-actual-trajectory). Write $X=2^k$, $N_X=X/32$, $L\ge X^2$. For uniform cells $x=n+j$, $X\le n<2X$, $0\le j<N_X$, let $\tau_L$ be the first shortcut above $L$ and $F_L$ the exit value. A cell with a finite exit has a selected positive odd split state $b=O(X)$ and a determined continuation to its exit.

Fix $c>0$ and $0\le u<0.30/(\gamma-1)$. Call an exiting cell selected here if after its split there is a window from §1 of size $m\ge ck$, starting within $u m$ shortcuts of the split and completed through the exit date or earlier. Set $\omega=0.30-u(\gamma-1)>0$. Then
$$
 \boxed{\begin{aligned}
 \Pr(\text{selected})+
 \sqrt k\sum_{y>L}\max_d\Pr(\text{selected},\tau_L=d,F_L=y)
  &\ll_{c,u} X^{-0.0691c\omega}.
 \end{aligned}}                                                     \tag{13}
$$
The first term is the fraction of the normalized squared error of the all-ones approximation carried by these cells, with normalization $XN_X$. Indeed, $T^r b+1\le(3/2)^r(b+1)$ and (4) imply $b+1\ge2^{\omega m}$. Thus $b\gg X^{c\omega}$. If $c\omega>1$ the class is empty for large $X$. Otherwise sum the single-split probabilities and the selected-date costs from this lower cutoff. The count $O(A^{0.93088})$ per $[A,2A)$ leaves enough slack to absorb the square-root cost above $\sqrt X$ exactly as in [§3 there](../research/record-cap.md#3-discarding-the-larger-origins). This uses the same [mixed Fourier input](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). Using the elementary count there gives the same assertion with $0.05$.

In particular let $C_L^{\rm rem}(H)$ be the finite reciprocal list price of [that upper](../research/record-cap.md#1-statement-and-construction), omitting starts with such a window through their exit. For the actual stay bit $b_L$ and its Hankel matrix the all-ones upper becomes
$$
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN_X}
 \ll_{c,u} C_L^{\rm rem}(H)+H^{-0.0691}+X^{-0.0691c\omega}
 \qquad(1\le H\le X).
$$
The approximant has rank one, denominator exponent zero, and divisible error zero. If the remaining price tends to zero on one cofinal sequence with $H\to\infty$, [the checked all-ones implication](../lean/ATG/OnesError.lean) yields boundedness. That upper on the price remains open.

More generally a single escaping odd path of length $N$ from fixed $a$ would have to satisfy (6) at all the admissible partitions. Forcing a deficit
$$
 \log R_{\rm new} \le E_N-\delta N
$$
for any fixed $\delta>0$ on arbitrarily late such partitions would suffice to rule out that path. A proof for all escaping paths would yield the official boundedness step. Neither the joint estimate nor the affine formula proves that any deficit occurs.

In particular (10) by itself cannot distinguish a small lift from an arbitrary word of gaps. Every finite word with $E_N\le CN$ has a positive odd lift $a\le2^{E_N+1}$ by the parity bijection, specifying also an odd endpoint. Thus (10) already demands abundant prime support for its suffixes with a possibly different constant. It is the **single starting height** in (7), together with repeated primes between different blocks as in (3), that can distinguish small lifts. No evidence here implies that general growing paths must incur this expense.

## 7. Context and finite checks

The [earlier radical window argument](radical-windows.md) charged shared primes of nearby rational labels. Here the loss is on the block constants themselves. The common-start case of (10) was also obtained independently within this project. For prior approaches see [n-0761b91ac5](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-0761b91ac5) for radical restrictions, [n-d711029350](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-d711029350) for successive changes and a fixed set of primes, and [n-013de96bed](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-013de96bed) for the normalization of equal-weight packets. [n-bd2eb57be0](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-bd2eb57be0) and [n-6b2c4d3567](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6b2c4d3567) give determinant methods with finite parameter ranges. The three tiles in §2 witness feasibility of the shared-prime test. The theorem in §1 needs no fixed tile alphabet. The prime in (3) can vary exponentially with the scale. Mali's corpus query “Collatz affine intercept parity words numerator prime factors radical generalized abc packet tiles divisibility” returned, among other sources, [Rozier on Collatz and abc](https://arxiv.org/abs/2306.15284). The indexed abstracts and citations give limited coverage.

Run `python packet_radicals.py` in this directory. It checks 5,250 endpoint divisor products on paths from the odd starts below 100, as well as the pairwise gcd relations from (12). It constructs four distinct packets for each of $m=12,15,18,20$ with primes $2707,19489,140521,524309$ respectively. It checks the affine formulas, signed congruences, prefix growth and trit valuations, and simulates the exact least positive lifts of the full words. The [data](packet_radicals.json) include those lifts in hexadecimal. For the alternatives with odd additions $-1$ and $+5$ the shift 817 is multiplied by the same coefficient and so is the rightmost term of the tile recurrence. The congruences still hold for these examples. A planted change at the last step of the first tested packet preserves the entire observed word while destroying its shifted divisibility. Thus the argument uses the exact affine law and also shares features with the other two laws.

These calculations do not estimate the onset in (4). There is no new official Lean result in this note.
