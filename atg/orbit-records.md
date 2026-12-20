# Can one exceptional orbit force a high tensor price?

**Yes, conditionally on the prescribed-target density input, for the family below.** The missing implication is a strict **upper** bound on selected signed approximations. This page proves a restriction on possible counterexamples and a reduction, with no proof of that upper bound. It also gives a direct obstruction to removing the future condition. See [the exact entropy argument](entropy-cut.md), [the ATG proof guide](main-proof.md), [finite checks](orbit_records.py) and [their output](orbit-records.json).

## 1. Turn a permanent failure into many records

Let $T$ be the shortcut, $j=3s\ge3$, $N=2^j$. For each **fixed** odd $m>1$ coprime to 3 put

$$
E_j(m)=\{1\le n<N:\ n\text{ odd},\ T^t n=m\text{ for some }0\le t\le8j,\,
 T^i m\ge m\text{ for every }1\le i\le 8j\}.
\tag{1}
$$

We use the external [AxiomMath prescribed-target theorem](https://github.com/AxiomMath/CollatzPositiveDensity/blob/c2e1f71e5ac8f54292d633cda70d23853c4e2c42/Challenge/Basic.lean#L52-L66) and the repository's [verification description](https://github.com/AxiomMath/CollatzPositiveDensity/tree/c2e1f71e5ac8f54292d633cda70d23853c4e2c42#formal-challenge). The challenge file states the goal with a placeholder. This project has not rerun that comparator. The input used here is only that for each such $m$, at least $\lfloor c_m N\rfloor$ odd starts below $N$ reach $m$ within $10.46\ln N$ ordinary steps, for some $c_m>0$. The shortcut skips only even outputs of the ordinary odd step, so an odd target occurs no later on its clock. Also $10.46\ln 2<8$.

If Collatz fails, take the least positive integer failing to reach 1. It is odd. After its next odd operation and division to the odd part, a failed odd integer coprime to 3 exists. Take the least **such** $m$. All later odd states are at least $m$ and the intervening evens exceed the next odd state. Consequently $|E_j(m)|/N\ge c_m/2$ for every large $j$. This applies equally to escape and a nontrivial cycle. Conversely, if Collatz holds, for each fixed $m$ the last condition of (1) eventually fails and the set becomes empty.

This uses the same counterexample amplification as the [paired last-branch proposal, n-a3364890cb](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a3364890cb). The present test dispenses with a uniform maximum over growing roots, prescribed last branches and precise arrival clocks. It loses their extra arithmetic structure. No density independent of $m$ is assumed.

## 2. The three records

At each binary position $0\le i<j$ choose either bit $i$ of $n$ or bit zero of $T^i n$. Every such choice gives a bijection of $\{0,\dots,N-1\}$ with $\{0,1\}^j$. Indeed on $n=a+2^i u$, $0\le a<2^i$, the first $i$ parities are fixed, and

$$
T^i n=T^i a+3^{J_i}u
$$

where $J_i$ counts odd inputs before $i$. Hence the latter bit is the former plus a function of earlier bits modulo 2. This triangular bijection permits e.g. alternating ordinary and orbit bits. Split the resulting word into $x,y,z\in V=\mathbb F_2^s$. For any set of starts let $E\subseteq V^3$ be its image and put $\delta=|E|/N$.

At the vertices of a unit equilateral triangle place the complex tensor

$$
Y_E=\sum_{(x,y,z)\in E}e_{x,z}\otimes e_{y,z}\otimes e_{x+y,z}.
\tag{2}
$$

The full tensor is $Y=Y_{V^3}$. Every two registers determine the entire word. No register alone does for the full set. Each one-site flattening of $Y$ has rank $2^{2s}$. Its log rank $2s$ falls short of the spectral target $3s$. This is why keeping one full word at a single site would test a different argument.

### An exact bound for arbitrary subsets

For every nonempty $E$ and every ordinary spectral system on the whole plane, the [irregular-support estimate](entropy-cut.md) gives

$$
H(Y_E)\ge\tfrac12\big(h(x,z)+h(y,z)+h(x+y,z)\big)
\ge j-\tfrac32\log_2(1/\delta),
\tag{3}
$$

using the uniform distribution on $E$. By rotational symmetry the three singleton cuts have equal aggregate weight. Their weights sum to $3/2$ by the shared-label law. Each mutual information is the marginal entropy because the complementary pair determines the register. Every marginal atom has at most $2^s$ preimages, giving the second inequality.

For the full set, equality follows also from [ATG Theorem A.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7023-L7049). In fact, for any one nonempty $E$ the lower bound by the **same entropy expression with the best probability law** can be refined whenever that law is the entropy maximum for its given one-site marginals. Arbitrary reweighting without that check is invalid.

## 3. Two simultaneous errors on an irregular subset

Here is a separate arithmetic argument. It upgrades a dense subset to a product target despite the fact that membership in $E$ cannot generally be read at any one site. Let $\mathcal P$ denote the supremum of the ordinary complex planar values. Suppose

$$
Y_E=Z+G+L,\qquad Z\in2^{-b}\mathbb Z,\quad G\in2^q\mathbb Z
\quad\text{entrywise},\qquad
\|L\|_F\le\epsilon\sqrt{|E|}.
\tag{4}
$$

Take integers $b\ge0$, $r\ge0$, $q>r+2s$. Define

$$
t=\left\lceil2^r/\delta\right\rceil,\quad
u=\sqrt{2^{-r}+2^{1-2r}}+(1+2^{-r})\epsilon/\sqrt\delta,\quad
a=\log_2(1+3u),\quad c=\frac{b+r+2s}{b+q}.
$$

When $a+c<1$ the following holds, with all logarithms in bits.

$$
\boxed{
\mathcal P(Z)\ \ge\ j-\tfrac32\log_2 t-
\frac{(a+c)(2/\sqrt3-1)j+\tfrac32\log_2 3}{1-a-c}.
}
\tag{5}
$$

### Proof

A shift $(x,y,z)\mapsto(x+u_1,y+u_2,z+u_3)$ on the full word space acts by local permutation matrices, with $u_1+u_2$ on the first part of the third register. Choose $t$ independent uniform shifts $\tau_i$. On each of the $N$ supported entries of $Y$, the random tensor $2^{-r}\sum_i\tau_i Y_E$ has entry distributed as $2^{-r}\operatorname{Bin}(t,\delta)$. Outside that support it is zero. Its expected squared Frobenius error relative to $Y$ is

$$
2^{-2r}t\delta(1-\delta)+(2^{-r}t\delta-1)^2
\le 2^{-r}+2^{1-2r}.
$$

Choose shifts attaining this upper bound. No independence between different entries is needed. Now average all three summands of (4) by the same operator. The norm contribution of the averaged $L$ divided by $\sqrt N$ is at most $2^{-r}t\epsilon\sqrt\delta\le(1+2^{-r})\epsilon/\sqrt\delta$. Together the real error ratio is at most $u$.

Apply the unnormalized Walsh matrix $W_{v,x}=(-1)^{v\cdot x}$ to the first part of each register and multiply the entire tensor by $2^{-2s}$. Indeed

$$
\sum_{x,y}(-1)^{a'\cdot x+b'\cdot y+c'\cdot(x+y)}
=2^{2s}\mathbf1_{a'=b'=c'}.
$$

The full tensor becomes a diagonal with $2^{2s}$ synchronized labels $(a',z)$. Since $W^*W=2^sI$, the whole operation multiplies Frobenius norms by $2^{-s/2}$, preserving the relative error. The new denominator and congruence budgets are $b+r+2s$ and $q-r-2s$. This precision charge cannot be discarded.

The diagonal has width value $(3/2)2s=j$. Sending its three indices to the centroid gives the excess bound $(\sqrt3-3/2)2s=(2/\sqrt3-1)j$. Apply [ATG Theorem 8.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2068), using $h(\theta,\alpha,\beta)\le\log_2 3$ and the conservative upper bounds $a,c$ for the two loss parameters. The transformed main summand costs at most $\mathcal P(Z)+(3/2)\log_2 t$, by the direct-sum selector inequality and restriction monotonicity. Rearrangement gives (5). ∎

The proof of (5) uses ATG's mixed-error theorem for a true diagonal **after** averaging and changing basis. Applying that theorem directly to an arbitrary indicator subset would leave a hypothesis unchecked. Independent local permutations of the records before the argument leave their price unchanged.

### Variant with no Walsh denominator

For the records $(x,y),(y,z),(z,x)$, the full tensor is already a product of three independent wire labels. The averaging argument is identical. In (5) replace $c$ by $(b+r)/(b+q)$ and require only $q>r$. The centroid excess is again $(2/\sqrt3-1)j$. For this variant an exact unperturbed lower bound is $H(Y_E)\ge\log_2|E|$. Read $x$ at its two endpoints, condition on it, then read $y$ and $z$ likewise. Three applications of [Corollary 4.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L738-L799) give the entropy chain rule, since each wire has length one. This particular strengthening uses literal shared registers.

## 4. A quantified remaining theorem

For each fixed $m$ in (1), it would suffice to prove the following for an unbounded sequence of multiples $j=3s$. One may choose the mixed-bit selector and either record convention separately at each scale.

* Produce (4) on $E_j(m)$ with $b=0,\ q=j^2,\ \|L\|_F\le\sqrt{|E_j(m)|}/j$.
* For some real sequence $g_j\to+\infty$, certify
  $$
  \mathcal P(Z)\le j-3\log_2 j-g_j.
  \tag{6}
  $$
  A sufficient certificate is a sum of $l$ restrictions of products of ordinary wires with maximum total weighted length at most $j-3\log_2 j-g_j-\tfrac32\log_2 l$. Signed summands are allowed. Every site, including any auxiliaries, must obey the single compatible spectral system before taking the supremum.

If a failure exists, the preceding density argument supplies one fixed $m$ with $\delta\ge c_m/2$. Choose $r=\lceil2\log_2 j\rceil$. Then $a+c=O_m(1/j)$ and $\log_2 t\le2\log_2 j+O_m(1)$. Formula (5) implies $\mathcal P(Z)\ge j-3\log_2 j-O_m(1)$, contradicting (6). Therefore all positive orbits reach 1, which gives both **noDivergentOrbit** and **noNontrivialCycle**. If Collatz holds then for fixed $m$ eventually all three summands can be zero, with spectral value $-\infty$. This makes (6) an equivalent target given the stated external input. The reduction supplies **no independent construction** of (6).

For exact unperturbed tensors, (3) already shows that any unbounded additive saving suffices. The two-error version permits integer congruence corrections and controlled real error, at the stated selector and precision cost. A fixed fractional saving suffices in (5) whenever $q/j\to\infty$, $b/q\to0$ and $\epsilon\to0$, by choosing $r\to\infty$ with $r=o(j)$.

## 5. Tests that any proposed upper certificate must pass

**Remove the future condition.** For $m=5$, the prescribed-target theorem still gives a fixed positive fraction of starts if the last condition of (1) is deleted. But $T(5)=8$ and $T^2(5)=4$. Thus (6) for this unguarded family is false. An estimate based only on the entrance arithmetic cannot suffice if it also applies to that family. This extends the control in [n-a3364890cb](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a3364890cb) to a signed tensor certificate.

**Keep only an initial parity cylinder, allow unlimited size.** For any positive $m$ coprime to 3, any $h\ge1$ and $0\le a<2^h$, there is a positive start congruent to $a$ modulo $2^h$ reaching $m$. Let $b=T^h a$ and let $d$ be its input odd count through $h$ steps. If $d=0$ use $a=0$ and $n=2^h m$. Otherwise $b$ is prime to 3 by the last odd step. There is $0\le r<2\cdot3^{d-1}$ with $2^r m\equiv b\bmod3^d$ since 2 generates the unit group. For the order assertion, $4-1$ has exactly one factor 3 and cubing a number congruent to 1 modulo 3 raises that valuation by one by the binomial expansion. Thus the order of 2 is $2\cdot3^{d-1}$. Set

$$
n=a+2^h(2^r m-b)/3^d.
$$

Then $T^h n=2^r m$. The affine identity holds for signed lifts too. A nonpositive integer cannot reach a positive one, so $n>0$. Also $n<(m+1)2^{h+2\cdot3^{h-1}}$. Consequently even a single target fills every fixed initial cylinder at some size. A spectral test based on which prefix labels ever occur becomes independent of that target. The size restriction in (1) is essential.

**Keep all records but remove dynamics.** Every bijection of the original $j$-bit start alphabet produces the same full tensor. The uniform lower bound against arbitrary subset permutations in (5) retains only density and incidence structure. It cannot tell whether a specific integer was selected. The earlier [Principia audit and controls](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9ee44e45c1) and the [joint-bit warning in n-b8d79e1e71](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b8d79e1e71) identify this failure for related proposals. A useful upper certificate must use the **specific** placement of records produced by the actual future guard.

### Reproduction

~~~sh
python atg/orbit_records.py
~~~

The displayed [JSON](orbit-records.json) records all 510 mixed triangular selectors through eight bits, 729 small deterministic decoder pairs for the exact deletion in the entropy argument and explicit cylinder lifts for five roots at three depths. The shift checks also test an auxiliary idea, assigning each covered row to its first successful translate. That calculation is valid **only when a full row identifier is readable at one site**. For (2) there is no such reader, so the proof instead uses dyadic averaging. The tests below directly check that averaging and the Walsh transform on a small alphabet.

The verifier checks all 584 Walsh entries for one, two and three bits in each group, and 765 variance identities for all nonempty subsets of the eight-word alphabet with one to three shifts and denominator two. These tests establish neither the analytic input nor the missing upper bound.
