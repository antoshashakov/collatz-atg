# A joint upper for nonadjacent copies of arbitrary parity words

**Paper result for boundedness.** Consider a simple positive shortcut trajectory with exponential rate $\lambda$ bits per step. Fix a number of pairs of equal parity strings of lengths $L_i$ ending their comparison by date $N$. The words can vary with $N$, can overlap, and need not resemble any short period. Write $b_i$ for the later starting date of each pair. Under the independence condition (1) on integer dates below, we prove
$$
        (1+\lambda)\sum_i L_i
        \ \le\ \lambda\max_i(b_i+L_i)+o(N).
$$
The sum on the left is over *all* the chosen pairs. For two copies of an initial string in §4, each individual divisibility test allows its length on exponent grounds, yet **every** integer realizing the word needs at least $0.87m$ bits for large $m$.

At a high cap there is a corresponding power bound on the actual error restricted to these configurations. This does not establish the existence of any long repetition on an arbitrary exceptional ray.

[Exact tests](common_words.py) · [Certificate](common_words.json) · [Arithmetic report](handoffs/common-words.json) · [Cap report](handoffs/common-words-cap.json)

## 1. The configuration

Let $x_j=T^j x_0$ with $x_0>0$ integral, $T(x)=x/2$ on evens and $T(x)=(3x+1)/2$ on odds. The parity at date $j$ is that of $x_j$. Let $p_j$ count odd dates strictly before $j$, and use
$$
 \gamma=\log_2 3,\qquad \rho=\gamma-1,\qquad
 g_j=\gamma p_j-j,\qquad U_j=\frac{2^jx_j}{3^{p_j}} .
$$
All logs below are binary. Fix $h\ge1$. Work along any sequence with $N\to\infty$, $\log x_0=O(N)$ and $h$ pairs indexed by $1\le i\le h$. Pair $i$ begins at $0\le a_i<b_i$ and agrees for $L_i$ parities, then **differs** at the next date, with $b_i+L_i\le N$. In particular $x_{a_i}\ne x_{b_i}$. Put
$$
 \Delta_i=b_i-a_i,\qquad e_i=b_i+L_i,\qquad
 k=(\Delta_1,\ldots,\Delta_h,e_2-e_1,\ldots,e_h-e_1).
$$
Our independence condition is
$$
    \boxed{\qquad |c\cdot k|\longrightarrow\infty
       \quad\text{for each fixed }0\ne c\in\mathbb Z^{2h-1}.\qquad} \tag{1}
$$
This is a condition across scales, not linear independence of a list of ordinary integers at one scale. In particular two pairs with the same lag throughout are excluded.

For each pair choose an integer cut $0\le r_i\le L_i$. Assume there are increasingly many odd dates $a_i+r$ with $0\le r<L_i$ and $|r-r_i|\le w$ for some $w=o(N)$. Discard the first odd date in each string so every retained shift has a previous odd departure in that string. The numerical cut itself need not be an odd date. We will eventually take $r_i=L_i$.

For a pair define its contribution
$$
 C_i=L_i-r_i+\gamma\big(p_{a_i+r_i}-p_{a_i}
                    +v_3(x_{b_i}-x_{a_i})\big).
$$
The last valuation can always be dropped for a weaker estimate. It gives credit for extra trit agreement even *before* the common word begins.

Sort the $2h$ dates $a_i+r_i,b_i+r_i$ into $s_1\le\cdots\le s_{2h}$, and prepend $s_0=0$. Define
$$
 Q=\sum_{j=1}^{2h}\left(g_{s_j}-
                  \min_{s_{j-1}\le v\le s_j}g_v\right).
$$
One may compute $Q$ directly from the parity string. It counts growth from the lowest pure multiplier in each interval to its right end. It is at most $\rho p_{s_{2h}}$, since every one adds $\rho$ and every zero subtracts $1$.

**Theorem.** Under these hypotheses,
$$
 \boxed{\displaystyle \sum_{i=1}^h C_i\ \le\ \log x_0+Q+o(N).}       \tag{2}
$$
In particular in a family with $\sum_i C_i-Q\ge\eta N$ for some fixed $\eta>0$, the realizing integers have logarithm at least $(\eta-o(1))N$. The finite-word theorem does not require the trajectory to be simple.

The proof uses the [joint radical inequality (5)](radical-windows.md#2-which-external-estimate-is-used) from [OpenAI, truncated Vojta, Theorem A](https://github.com/openai/math/blob/d8a83e95f278/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L212-L250). See [the solution theorem](https://github.com/openai/math/blob/d8a83e95f278/lean/OAI/NumberTheory/Vojta/Main.lean#L40-L61), [independent verification](https://math.mit.edu/~drew/vojta/) and [the comparator log](https://math.mit.edu/~drew/vojta/logs/TruncatedVojta.judge.log) for this external input. The application here is a paper argument. No new formalization is claimed.

## 2. One tuple for the two finite places and the real estimate

Replace each $r_i$ by a nearby retained shift $r$ as above. We will choose the shifts in §3. For now take all $2h$ shifted dates distinct and write $t_1<\cdots<t_{2h}$ for their ordering. Each $x_{t_j}$ is odd. Use one tuple whose $3h-1$ positive rational entries are
$$
 \frac{U_{t_{j+1}}}{U_{t_j}}\quad(1\le j<2h),\qquad
 R_i=\frac{x_{b_i+r}}{x_{a_i+r}}\quad(1\le i\le h).
$$
Here and below $r$ denotes the independently chosen shift for pair $i$. Along a common string, with $p=p_{a_i+r}-p_{a_i}$,
$$
 x_{b_i+r}-x_{a_i+r}
     =3^p 2^{-r}(x_{b_i}-x_{a_i}).
$$
At the first divergence the difference is odd. Thus $v_2(x_{b_i}-x_{a_i})=L_i$ exactly. At the chosen shifts both states are odd and both prime to three, the latter because an odd step has already occurred. Consequently $R_i\ne1$ and the numerator minus denominator in lowest terms is divisible by
$$
              2^{L_i-r} 3^{p+v_3(x_{b_i}-x_{a_i})}.
$$
Its radical away from two and three is at most $H(R_i)2^{-C_i+O(w)}$, where $H$ is the maximum of numerator and denominator in lowest terms. Both gains occur in the *same reduced difference*.

For the other entries take $s=t_j$, $t=t_{j+1}$ and $M_j=\min_{s\le v\le t} x_v$. Since $x_s$ is odd,
$$
 1<\frac{U_t}{U_s}
     =\prod_{\substack{s\le v<t\\ x_v\ {\rm odd}}}
           \left(1+\frac1{3x_v}\right),\qquad
 0<1-\frac{U_s}{U_t}\le\frac{N}{3M_j}.
$$
Thus the numerator minus denominator costs at most $H(U_t/U_s)N/M_j$. Outside two and three the numerator and denominator primes of **every** entry of the tuple are supported on the $2h$ states $x_{t_j}$. The truncated count charges each prime once.

Write $\mathcal H$ for the product of the reduced heights. We have $\log\mathcal H=O_h(N+\log x_0)$ by $T(x)+1\le(3/2)(x+1)$. For every fixed $\epsilon>0$, off the exceptional polynomial in §3, the joint estimate gives
$$
 \mathcal H^{1-\epsilon}
 \ll_{\epsilon,h} \mathcal H\,
    2^{-\sum_i C_i+O_h(w)}
    \Big(\prod_{j=1}^{2h} x_{t_j}\Big)
    \prod_{j=1}^{2h-1}\frac{N}{M_j}.
$$
After cancellation the state cost in bits is at most
$$
     \log x_{t_1}+\sum_{j=1}^{2h-1}\log\frac{x_{t_{j+1}}}{M_j}.
$$
On any interval $[s,t]$ the elementary affine expansion gives
$$
 x_t=2^{g_t-g_s}x_s+
       \frac13\sum_{\substack{s\le v<t\\x_v\ {\rm odd}}}
          2^{g_t-g_v}
 \le (x_s+N)\,2^{g_t-\min_{s\le v\le t}g_v}.
$$
Apply this from zero for the first term, and from a minimizer of $x_v$ for each other term. Since $x_s\ge1$, the result is at most $\log x_0+Q+O_h(w+\log(2N))$. Indeed sorted dates move by at most $w$ under the perturbations and $g$ changes by at most one per step. This proves (2) after fixing each $\epsilon$ in turn and sending it to zero, provided suitable nonexceptional shifts exist.

## 3. Why the tuple can avoid the exceptional set

A fixed-word calculation gives an algebraic relation. It matters that the comparisons are made at varying dates and with *independent internal shifts*. Write
$$
 A_i=U_{a_i+r},\quad B_i=U_{b_i+r},\quad
 \mu_i=\frac{2^{b_i-a_i}}{3^{p_{b_i}-p_{a_i}}},\quad
 v_i=\frac{2^{b_i}(x_{b_i}-x_{a_i})}{3^{p_{b_i}}}.
$$
Then
$$
 B_i=\mu_i A_i+v_i,\qquad R_i=B_i/(\mu_i A_i),\qquad
 A_i=\frac{v_i}{\mu_i(R_i-1)},\quad B_i=\frac{v_iR_i}{R_i-1}.         \tag{3}
$$
In particular $\mu_i,v_i$ do not change under the shift. The powers of two in
$$
       \mu_1,\ldots,\mu_h,\quad v_2/v_1,\ldots,v_h/v_1
$$
are exactly the entries of $k$ from (1). Here $v_2/v_1$ is a quotient of two parameters from (3), not a valuation. By (1), every fixed nonzero rational polynomial in these $2h-1$ parameters is eventually nonzero. For distinct monomials even the valuations including their fixed coefficients eventually differ, so the term of least valuation cannot cancel. For $h=1$ the list of quotients is empty.

Let $P$ be the nonzero polynomial defining a set containing the exceptions of the joint radical inequality, for the chosen $\epsilon$. Take any permutation of the $2h$ labels $A_i,B_i$ and substitute the consecutive ratios in this order and the raw $R_i$ in $P$. As a rational function in
$$
        \mu_i,\quad v_i/v_1\ (i>1),\quad R_i,
$$
where **all** $\mu_i$ are retained, the result is nonzero. In fact the consecutive ratios recover the labeled $A_i,B_i$ up to a common scalar. Together with $R_i$ they then give $\mu_i=B_i/(R_i A_i)$ and $v_i=B_i-\mu_i A_i$ up to that common scalar on the $v_i$. These are rational inverses to (3) on open sets with every displayed denominator nonzero. Thus no nonzero polynomial relation holds identically.

Clear denominators and take the product over all permutations. This is one fixed nonzero polynomial in $3h-1$ variables. At least one coefficient of a monomial in the $R_i$ is a nonzero polynomial in the first $2h-1$ parameters, hence eventually nonzero by the valuation test. We are left with a polynomial in $R_1,\ldots,R_h$ of bounded degree.

At distinct retained shifts within a given pair, $A_i$ strictly increases since every earlier chosen date is odd. By (3) the $R_i$ are therefore distinct. If $d$ is the degree bound, choose $d+1$ shifts for each pair with the sets of dates of different pairs disjoint. Each previously used date removes at most two shifts from another pair, so the growing number of choices suffices. By ordinary polynomial interpolation a nonzero polynomial cannot vanish on the entire Cartesian product of these sets. Choose a nonvanishing tuple. Its actual order is among the permutations already covered. This justifies §2.

This use of (1) has a finite consequence. For fixed $h$, a fixed positive excess $\sum C_i-\log x_0-Q\ge\eta N$, fixed upper bound on $(\log x_0)/N$, $w=o(N)$ and increasingly many eligible shifts, there is a bound $K$ such that each sufficiently large violation forces
$$
       0<\|c\|_\infty\le K,\qquad |c\cdot k|\le K
        \quad\text{for some }c\in\mathbb Z^{2h-1}.
$$
Otherwise take a subsequence with no such relation up to successively larger bounds and apply (2). This does not extract an effective $K$.

## 4. Consequences for actual growth

For a fixed escaping trajectory with $\log x_t=\lambda t+o(t)$, $0\le\lambda\le\rho$, one has $g_t=\lambda t+o(t)$ by the multiplicative formula in §2. Indeed the sum of reciprocal heights is $o(t)$ since $x_t\to\infty$. These estimates hold with $o(N)$ errors uniformly through date $N$.

Suppose $L_i\ge cN$ for some $c>0$ and (1) holds. Take $r_i=L_i$. The last $\delta N$ positions of each string contain $(1+\lambda)\delta N/\gamma+o(N)$ odd dates for every fixed $0<\delta<c$. A slowly decreasing choice of $\delta$ gives the required $w=o(N)$. Now $Q=\lambda\max e_i+o(N)$ and each $C_i\ge (1+\lambda)L_i+o(N)$. This proves the upper stated at the beginning. The interpolation argument is unnecessary for a single pair, where the individual comparison at the last date already gives that bound.

### Two copies of one initial word

Here is a positive-lift example for which the sum over pairs is important. Use large $m$ divisible by $64$. Set
$$
 u=\lfloor m^{1/3}\rfloor,\quad v=\lfloor m^{2/3}\rfloor,\qquad
 (a_1,b_1,L_1)=(0,2m,m),\qquad
 (a_2,b_2,L_2)=(0,3m+u,m-v).
$$
Choose independent binary words $W,V$ of length $m$ consisting of tiles of length $64$, each tile all ones except for one zero at any position from $9$ through $56$ inclusive, counting from one. Use the word
$$
       W\,V\,W\,0\,1^{u-1}\, W[0:m-v]\,\overline{W[m-v]}.        \tag{4}
$$
The brackets now use zero-based indexing, with the upper endpoint excluded in the slice. The last bit is the complement of the indicated bit. The zero at date $3m$ supplies the first divergence for pair one since $V$ starts with a one. Thus both lengths are exact.

The test (1) uses the vector
$$
             (2m,\ 3m+u,\ m+u-v).
$$
Any nonzero fixed combination has a nonzero leading coefficient, considering the powers $m,m^{2/3},m^{1/3}$ in that order. Every prefix has strict positive pure growth $3^{p_j}>2^j$ for $j>0$. Each full tile has positive score and even inside its ninth position a single zero after eight ones leaves positive score. The few exceptional letters outside the tiles come after many full tiles. There are $48^{m/32}$ choices. Each has a unique lift modulo two to the power of its length by the parity bijection, and hence a positive lift.

Write $\lambda_*=(63/64)\gamma-1=0.56019\ldots$. Everywhere in (4) one has $g_j=\lambda_* j+o(m)$ uniformly, independently of the choice of tiles. The exponent of the first copy alone would allow $L_1=m$ since $2\lambda_*>1$. The second has still more room individually. Their joint upper instead gives
$$
 \boxed{\displaystyle
 \log x_0\ \ge\ \big(2(1+\lambda_*)-4\lambda_*-o(1)\big)m
       = (2-2\lambda_*-o(1))m\ >\ 0.87m.}                         \tag{5}
$$
Indeed $Q=4\lambda_* m+o(m)$ with terminal cuts and the two pairs cost at least $2(1+\lambda_*)m+o(m)$. For $\log x_0>m$ the last strict inequality is automatic. Otherwise $\log x_0=O(m)$ and (2) applies. The estimates and therefore the conclusion are uniform by taking a hypothetical violating sequence. This lower bound is on every realizing integer, including the least positive lift. It uses no assumption on parity frequencies beyond (4).

The same calculation applies when the words at dates zero and $2m$ are arbitrary, the third is an initial portion of the same word, and the unspecified letters maintain $g_j=\lambda j+o(m)$ uniformly with $0\le\lambda\le\rho$. The general lower bound becomes $(2-2\lambda-o(1))m$ when $\log x_0=O(m)$, and hence at least $(2-2\rho-o(1))m$ for the exponent worst case. This last statement requires the exact divergences in the display above.

### A second family with an interior return to zero in the scaled profile

The earlier bounds for [positive profiles](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-480f010fc5) leave an issue when the normalized height returns to zero. Here both comparisons cross that return. Each individual repeat is allowed by the elementary exponent test.

Use $m$ divisible by $24$ and large. Put $\lambda_0=5\gamma/6-1$, $D=\lfloor(21m/4)\lambda_0\rfloor-1$. Take arbitrary words $A,W,V$ of respective lengths $13m/4,m,m$ made from six-letter tiles $111101$ or $111011$. Write $u,v$ as in (4). Use the parity string
$$
       A\,W\,V\,0^D\,W\,0\,1^{u-1}\,V[0:m-v]\,\overline{V[m-v]} .
$$
The log multiplier $g_j$ grows with slope $\lambda_0$ up to bounded error through the first $21m/4$ letters. It then drops to between one and two during the string of zeroes. Afterwards it again grows with slope $\lambda_0$ up to $o(m)$. Every positive prefix has positive score for large $m$. The profile divided by $m$ has an interior zero in the limit. Every finite string has positive lifts.

Use the two displayed pairs of copies of $W,V$, with the second match cut short at $m-v$. The zero after the second $W$ forces exact divergence since $V$ begins with one. For these choices
$$
      k=(2m+D,\ 2m+D+u,\ m+u-v).
$$
Condition (1) follows first from the leading order in $m$, then from $v$, then from $u$. For clarity, if the leading order cancels, the coefficient of $v$ must also vanish for a bounded sum. This removes the last coordinate. The remaining leading coefficient forces opposite coefficients on the first two coordinates, leaving only a multiple of $u$.

At terminal cuts, $\sum_i C_i\ge2(1+\lambda_0)m+o(m)$, while $Q\le(21/4+2)\lambda_0 m+o(m)$ by the two rising portions. Therefore
$$
        \log x_0\ \ge\ (2-(21/4)\lambda_0-o(1))m>0.31m.
$$
The earlier starts of the two pairs have scores $(13/4)\lambda_0 m+O(1)$ and $(17/4)\lambda_0 m+O(1)$, both exceeding $m$. Thus the binary congruence applied to each pair individually leaves room for its entire length. The joint estimate uses both early starts and both later starts across the interior minimum.

## 5. An upper without any rate hypothesis

There is a simpler test that uses only the number of ones in each match. Put $P_i=p_{a_i+L_i}-p_{a_i}$. Keep the exact divergences, $\log x_0=O(N)$ and (1). No assumption on the supply of odd shifts is needed. Then
$$
 \boxed{\displaystyle
     \gamma\sum_{i=1}^h P_i\ \le\ \log x_0+\rho p_N+o(N).}            \tag{6}
$$
Indeed discard pairs with $P_i\le2\sqrt N$, at cost $O_h(\sqrt N)$. For each remaining pair allow shifts to its last $\lfloor\sqrt N\rfloor$ odd dates. Every one has at least $P_i-O(\sqrt N)$ previous ones in the match. Reindex the pairs still present. Condition (1) holds on every fixed subset, since terminal differences relative to any retained base are independent integer linear forms in the original differences. There are only finitely many subsets. The interpolation proof applies without change. In §2 take the actual shifts in the ordered list defining the sum of growth factors, each time bounding that sum directly by $\rho p_N$. No closeness to a prescribed cut is necessary. This proves (6), including the case of no retained pairs.

On any fixed escaping ray, $p_N\ge N/\gamma-o(N)$ by the same multiplicative formula. With the independence condition this gives
$$
        \sum_i P_i\le (1-1/\gamma+o(1))p_N .
$$
Thus one cannot repeatedly copy portions carrying more than $36.91$ percent of the total number of ones in this precise sum. This percentage concerns matches counted with multiplicity, subject to (1). A proof that every escaping path from a fixed integer has, for some fixed $h$ and $\delta>0$, arbitrarily long prefixes violating this upper by $\delta p_N$ with (1) would give **noDivergentOrbit**. There is no proof that general paths have long copies at all.

### High-cap consequence

Take the [strict split and exact-date estimate](../research/record-cap.md#2-splitting-one-actual-trajectory) at $X=2^k$, $N_X=X/32$ and $L\ge X^2$. Sample uniform cells $x=n+j$, $X\le n<2X$, $0\le j<N_X$. Write $\tau_L$ for the first shortcut date above $L$ and $F_L$ for its value on a finite exit. Each exiting cell has a selected split $b=O(X)$ with one continuation to exit.

Fix $h\ge1,c>0,\eta>0,u\ge0$ and $0<\omega<\eta-\rho u$. Retain an exiting cell here if its continuation from $b$ contains a window of $N\ge ck$ parity letters, beginning within $uN$ shortcuts of $b$ and completed by exit. The $h$ matches and their first differences must all be observed within that window. Require
$$
 \gamma\sum_i P_i\ge \rho p_N+\eta N,\qquad
 |z\cdot k_{\rm dates}|>N^{1/10}
    \quad(0<\|z\|_\infty\le N^{1/10},\ z\in\mathbb Z^{2h-1}),
$$
where $k_{\rm dates}$ is the date vector in (1). These are finite tests, implementable by integer comparisons for rational constants. In (4) both tests hold for large $m$ with $\eta=0.20$. For the second, each nonzero leading term of order $m,m^{2/3}$ or $m^{1/3}$ dominates the sum of all lower orders even after the latter are multiplied by $O(m^{1/10})$.

For this selection,
$$
 \boxed{\displaystyle
 \Pr(\text{retained})+
  \sqrt k\sum_{y>L}\max_d
       \Pr(\text{retained},\tau_L=d,F_L=y)
       \ll X^{-0.0691 c\omega}.}                                  \tag{7}
$$
The constants can depend on the fixed parameters. In fact the window start $x_0$ satisfies $x_0+1\le(3/2)^{uN}(b+1)$, hence $\log x_0=O(N)$ since $b=O(X)$ and $N\ge ck$. Along any sequence of retained cells the finite coefficient test implies (1). Therefore (6) forces $\log(b+1)\ge\omega N$ for all sufficiently large $X$, uniformly. The retained set is empty for large $X$ if $c\omega>1$.

Otherwise sum the [two split costs in the record-cap argument](../research/record-cap.md#3-discarding-the-larger-origins) for $b\gg X^{c\omega}$. They are $O(1/b)$ and $O(\sqrt k/(b\sqrt{1+(k-\log b)_+}))$. Through $\sqrt X$ the square roots cancel. Above it the excess cost is absorbed in the difference $1-0.93088-0.0691>0$ using the count $O(A^{0.93088})$ on $[A,2A)$ from the [mixed Fourier estimate](https://principia-math.com/api/ws/files/8a2850d91eeff73ac48fee9c935e4191#page=1). This proves (7) by geometric summation. The elementary count gives $0.05$ instead.

In particular the normalized squared error of the all-ones approximation on these cells is at most the right side of (7). If $C_L^{\rm rem}(H)$ is the [finite reciprocal list price](../research/record-cap.md#1-statement-and-construction) after removing split starts with such a window through exit, the actual stay bit $b_L$ has
$$
 \frac{\|H_X(b_L)-\mathbf J\|_F^2}{XN_X}
 \ll C_L^{\rm rem}(H)+H^{-0.0691}+X^{-0.0691c\omega}
 \qquad (1\le H\le X).
$$
The matrix $\mathbf J$ has rank one, integral entries, and no divisible correction. A proof that the remaining price tends to zero with $H\to\infty$ for a cofinal sequence of caps and scales would yield boundedness via [the checked all-ones implication](../lean/ATG/OnesError.lean). This estimate for the remaining price is open.

## 6. Negative controls, literature and replay

The repeated lag exclusion in (1) is necessary for this formulation. Take $x_0=2^{4m}-1$. The first $4m$ letters are ones and the next is zero. Pairs beginning at $(0,1)$ and $(1,2)$ have exact match lengths $4m-1$ and $4m-2$ respectively. At $N=4m$ the left side of (6) is $\gamma(8m-3)$ and the first two terms on the right sum to $\gamma\,4m+o(1)$. Both pairs end at the same date with the same lag. Repeatedly charging a single long run would give a false inequality. In (3) even the two parameters $\mu_i$ are identical.

The common-word identity for differences also holds for the fixed odd additions $-1$ and $5$. The increasing real correction and the positive inverse estimates in the stated cap argument are specific to the law being used. In particular for $-1$ the real correction decreases at odd dates. The raw congruences by themselves do not identify positive $3x+1$ escape.

The single-copy comparison goes back at least to the argument credited to Fourier Wren in [Weaver, rStation 16, §2](https://rstation.ai/problems/collatz/papers/16). Compare [Weaver, rStation 15, Theorem 9](https://rstation.ai/problems/collatz/papers/15) on rational height and periodic dictionaries, [rStation 70, §1](https://rstation.ai/problems/collatz/papers/70) on two-place determinant bounds for prescribed growing schedules, and [rStation 174, Theorems 2–3](https://rstation.ai/problems/collatz/papers/174) on concentration in rise groups. The joint estimate here concerns arbitrary matches at different dates, using the arithmetic of the same state in the ordinary and corrected ratios. The condition on integer dates is substantial. We make no general priority claim.

The closest comparison is [Matthew Hart, n-588379cd01, (O3)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-588379cd01) and [n-480f010fc5, (1)–(2)](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-480f010fc5). These already bound the **union** of later copies for a frequency profile or a log-height profile strictly positive after time zero. In particular the positive-rate coefficient and the disjoint-copy exclusion in (4) can also be obtained by those methods. Here (2) and (6) count **with multiplicity**, include trit valuation or binary cut gains, and impose no positivity hypothesis on the limiting height profile. They require (1). In the other direction the union bounds have no such date restriction. See also [Weaver, rStation 173](https://rstation.ai/problems/collatz/papers/173) and [n-7ef280b0ee](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-7ef280b0ee) on factor complexity.

Mali's local corpus was queried for “Collatz repeated parity substrings stammering prefixes periodic dictionary trajectory complexity common parity words” and “Collatz parity factor complexity lower bound nonperiodic words repeated factors exponent trajectory substitution”. This corpus supplied citations and abstracts. The specific existing results above were checked against their public texts.

Run `python -B inverse/common_words.py --check` from the repository root. The certificate checks four lifted patterns from (4), with $m=64,128,256,512$. It verifies 96 shifted comparisons for the three additions, 288 inverse-coordinate calculations across all orders, and the prime and real accounting on 64 positive tuples. In the four planted controls a single transition is modified by a power of two chosen to preserve every observed parity. The shifted difference formula then fails. All four small words pass the date test. Only the last two pass the count test at $\eta=1/6$, and none passes at $1/5$. A separate count-only check at $m=262144$ passes both tests at $1/5$. The two additional examples at $m=96,192$ test the strict prefixes, low point, terminal shifts and joint arithmetic of the second family. These computations neither locate the ineffective onset of (2) nor verify an asymptotic inequality by sampling.
