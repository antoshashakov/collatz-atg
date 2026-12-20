# Linear rank in any fixed relative interval of any positive progression

**Paper result.** Let $f$ be a nonconstant binary label on the positive integers satisfying $f(Tx)=f(x)$ for the shortcut $T$. Fix integers $A,D>0$ and a real $\delta>0$. There is $c=c(A,D,\delta)>0$ such that, for every sufficiently large integer $X$, the Hankel matrix

$$
 \left(f(A+D(n+j))\right)_{\ X\le n<(1+\delta)X,\ 0\le j<\lfloor cX\rfloor}
$$

has full column rank over every field. The onset can depend on $f$. The same result holds for a finitely defective binary label whose two colours have representatives prime to 3 above the defects. The construction is for existence. Its constants can be extremely small.

[Local rigidity lemma](hankel-windows.md#proof-step-2-two-substitutions-force-a-constant) · [Exact inverse path checks](checks/progression.py) · [Handoff](handoffs/hankel-progressions.json)

## 1. Why this is a different problem from automaticity

[Monks](https://monks.scranton.edu/content/pubs/SufficiencyRev4.pdf) shows that every arithmetic progression reaches every orbit component. The [single-progression Mahler argument](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-548baea14e) recovers unit labels from a fixed progression by finitely many affine sections. These global results allow representatives far from the requested interval. A local dependence could change with $X$.

The new ingredients below are a choice of a **common slope** across the residue classes, a tunable inverse path to place the queries inside the prescribed window, and gluing reversible recurrences on overlapping windows. They let the width grow proportionally to $X$. In particular a rank defect on an unbounded sequence of these windows for the reaches-one bit would give both official steps. No such upper bound is proved here.

## 2. A finite common-slope family

Write $D=2^u 3^v d$ with $(d,6)=1$. After $u$ steps the sample $A+Dn$ becomes $c_0+3^{s_0}d\,n$, where $c_0=T^u A$ and $s_0=v+O_u(A)$. The slope is odd. We use words in time order. A parity pair $10$ acts by $(3x+1)/4$ and $01$ by $(3x+2)/4$. On a parameter of odd slope any binary path of length $h$ can be forced by restricting to one residue modulo $2^h$. Indeed either desired parity chooses one bit, and after division by 2 the new slope is odd.

If $d=1$ take $k=0$. Otherwise take $p$ to be the order of $3/4$ modulo $d$, and $k=1+(d-2)p$. Start with $k$ copies of $10$. In any block with $j=0,p,\ldots,(d-2)p$ blocks still to follow, replacing $10$ by $01$ adds $(3/4)^j/4=1/4$ modulo $d$ to the final value. The changes add because both choices have the same slope. In this calculation the initial value modulo $d$ is always $c_0$. By taking $0,\ldots,d-1$ changes we obtain every residue.

Thus there are $r_e\in[0,2^{2k})$ and integers $C_e\equiv e\bmod d$ for all residues $e$ such that, with $s=s_0+k$,

$$
 T^{u+2k}\big(A+D(r_e+2^{2k} t)\big)=C_e+3^s d\,t\qquad(t\ge0). \tag{1}
$$

## 3. Put inverse paths at prescribed sizes

Let $m$ be a positive multiple of the order of $3/2$ modulo $d$ (use order 1 for $d=1$). Fix a clock $\ell\ge m+2\cdot3^{m+s-1}$. For every sufficiently large unit $x$ we will find a sample index $n$ with

$$
 T^{u+2k+\ell}(A+Dn)=x,\qquad
 n=\gamma\,2^\ell 3^{-m} x+\beta,\quad \gamma=\frac{2^{2k}}{3^s d}. \tag{2}
$$

Only $\beta$ varies with the residue of $x$ modulo $d3^{m+s}$, for fixed $m,\ell$.

Choose $e\equiv 2^\ell 3^{-m}x\bmod d$, set $C=C_e$, and choose $0\le h<2\cdot3^{m+s-1}$ with

$$
 2^h(x-3^m2^{-\ell}C)\equiv3^m2^{-m}-1\pmod{3^{m+s}}. \tag{3}
$$

Both sides after removing $2^h$ are units, and 2 generates the units modulo every positive power of 3. One elementary check is that $v_3(4^{3^j}-1)=j+1$, by cubing successively. Equation (3) also holds modulo $d$ since both sides vanish there by the choices of $m,e$.

Now put

$$
 P=2^{\ell-m-h}\left(2^m\frac{2^h x+1}{3^m}-1\right).
$$

The congruence modulo $3^m$ makes this an integer. Starting at $P$, perform $\ell-m-h$ halvings, $m$ odd shortcuts and $h$ halvings to get $x$. The odd part is legal since after $i<m$ of its steps the value is $2^{m-i}(2^h x+1)/3^{m-i}-1$. Moreover

$$
 3^m(P-C)=2^{\ell-h}
 \left(2^h(x-3^m2^{-\ell} C)-(3^m2^{-m}-1)\right).
$$

Thus $P\equiv C\bmod 3^s d$. Set $t=(P-C)/(3^s d)\ge0$ for large $x$ and $n=r_e+2^{2k}t$. Equation (1) proves (2). Since the branches are fixed on a residue class, the index there is affine. The slope in (2) is independent of the class.

## 4. Glue the recurrences

Suppose there is a column dependence in the displayed matrix of width $N=\lfloor cX\rfloor$, where $c<\delta/4$ will be fixed below. As in [the local argument](hankel-windows.md#proof-step-1-extend-any-dependence-to-a-two-sided-recurrence), a two-sided sequence $g$ of translate dimension at most $N$ agrees with $n\mapsto f(A+Dn)$ for $X+N\le n<(1+\delta)X$. A single-term dependence can use $g=0$.

The numbers $\gamma 2^b 3^{-m}$, with $b\in\mathbb Z$ and $m$ running through the positive multiples allowed in §3, are dense in the positive reals by irrational rotation modulo 1 of $m\log_2 3$. Choose finitely many such numbers $\rho_i=\gamma2^{b_i}3^{-m_i}$ so that the open intervals

$$
 J_i=\{z:1+\delta/3<3\rho_i z<1+2\delta/3\}
$$

cover $[1,8]$. Retain intervals meeting this segment. Their overlap graph on the segment is connected. Adjacent intervals in this graph overlap on a set of positive length.

Choose a single integer $K$ so large that $\ell_i=K+b_i$ meets the clock requirement of §3 for every $i$. Put $Y=X/2^K$ and $L=d3^{s+\max_i m_i}$. For $Y\le t\le8Y$ with $t/Y\in J_i$, apply (2) to $x=3t+2$. Its sample index is

$$
 n=2^K\rho_i(3t+2)+O(1)=3\rho_i(t/Y)X+O(1).
$$

The constants are fixed before $X$ grows. Thus $n$ lies in the interval of agreement of $g$ for all large $X$. On each residue $t\bmod L$, $n$ is a fixed affine function of $(t-t_0)/L$ of positive integer slope. All intermediate values on the finitely many fixed paths tend to infinity with $X$, so finite defects are harmless.

For each residue and each interval we now have a two-sided sequence of translate dimension at most $N$ representing $f(3t+2)$ there, by sampling $g$ on an arithmetic progression. On an overlap of relative length $\lambda>0$ the two sequences agree on at least $\lambda Y/L-O(1)$ consecutive terms in this parameter. Choose $c>0$ sufficiently small that this exceeds $2N$ for every adjacent pair, and that $Y-O(1)>2LN$. Such a fixed $c$ exists since only finitely many overlaps are used. The reversible-recurrence test makes the two sequences identical everywhere. By connectivity there is one sequence per residue.

Interleaving the $L$ sequences gives a two-sided $B$ of finite translate dimension. For clarity, an arbitrary interleaving of $L$ sequences of dimension $N$ would only give the easy bound $L^2N$. Here one may use just one index $i$ to represent all the sequences globally after gluing. For that $i$ all sample indices have the same slope on advancing $t$ by $L$, independent of the residue. Hence the span of the translates by multiples of $L$ has dimension at most $N$, being an image of the translate span of $g$. The full span has dimension at most $LN$.

On $Y\le t\le8Y$ the resulting $B(t)$ is $f(3t+2)$. For $Y\le t\le2Y-1$ the required identities

$$
 B(4t+2)=B(t), \qquad B(3t)=B(4t)
$$

hold by two halvings and by the common value $f(6t+1)$ respectively. There are more than $2LN$ consecutive such $t$ for large $X$, so the identities extend globally. The [rigidity lemma](hankel-windows.md#proof-step-2-two-substitutions-force-a-constant) forces $B$ to be constant.

For each colour pick a fixed unit witness. Under exact invariance such a witness follows by taking an odd shortcut after stripping powers of two. Powers of two multiplying this witness can be chosen to give residue 2 modulo 3. The allowed values then run in a geometric progression of ratio 4. The interval $[3Y+2,24Y+2]$ contains a member for each colour when $Y$ is large. Thus $B$ assumes both values. This contradiction proves the claim.

## 5. Tests, use and limitations

The assertion gives a uniform, linear lower bound for the number of independent translates on every large relative window of a fixed progression under failure. In [the growing-width ATG test](hankel-precision.md) one may replace $H_X$ by this matrix, trimming its width down to a multiple of 16 if needed. An upper bound satisfying that test on one unbounded subsequence would suffice for both official steps.

The argument must keep $A,D,\delta$ fixed before $X$ grows. Solving only for isolated sample points would not give the long affine subsequences required in §4. The case $3x+5$ with the nonconstant periodic mark $5\mid x$ falsifies the result for that map, including on $D=1$. In §2 swapping the odd and even moves would then add $5/4$ instead of $1/4$ and would not cover residues modulo 5. The identities used in §4 would also change.

Run `python rigidity/checks/progression.py --check`. The [exact certificate](evidence/progression.json) tests 1,117 paired lifts, including consecutive parameters in a fixed residue class, with all unit residues checked in the four smallest examples. The larger examples test representatives for each coprime residue and selected halving counts. They check signs, legal branches, clock lengths and slope normalization. Uniform coverage and the scale selection use the proof above.
