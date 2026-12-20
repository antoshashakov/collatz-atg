# A single exception forces a full geometric lower bound

[Positive translates](isolation.md) · [Cyclic Fourier transfer](cyclic-transfer.md) · [Exact replay](../checks/diagonal.py) · [Handoff](handoffs/first-exception.json)

**Status.** The construction is an elementary paper deduction. The spectral inequality uses [ATG, Theorems 5.8 and 8.1](../preprints/arithmetic-tensor-geometry.pdf), as external inputs. We produce a shared label without an entropy or density assumption. The opposite inequality from the dynamics remains open.

## Which sequence?

Use the shortcut $T(2n)=n$, $T(2n+1)=3n+2$. Let $a$ indicate one of three events on positive starts.

1. The orbit never reaches 1.
2. The orbit is unbounded.
3. The orbit eventually enters a cycle disjoint from 1.

All are invariant under one step and $a(1)=0$. In case 3 use **eventual entry**, since a preperiodic start need not itself be periodic. If $a$ is nonzero it has a least support point $m>1$, necessarily odd since $a(2n)=a(n)$. Ruling out this $m$ proves respectively both open steps, boundedness alone, or absence of nontrivial cycles alone. The ordinary map inserts an intermediate even number after each odd shortcut input. This preserves the three events.

A finite version avoids querying the infinite outcome. For $m>1$ and integer $t\ge0$ set

$$
 a_{m,t}(n)=\mathbf 1\{T^j n\ge m\text{ for all }0\le j\le t\}.
$$

It vanishes below $m$. At a least counterexample, invariance gives $a_{m,t}(m)=1$ for **every** $t$. Conversely, a time with $a_{m,t}(m)=0$ gives a strictly smaller positive iterate. Such a time for each odd $m>1$ proves Collatz by induction.

## A convex weight separates a tie

Fix $2\le d\le(m+1)/2$, $q\ge1$ and $0\le i,j,k<d$, all integral. The inputs lie in $[1,2m-1]$. For either $h=a$ or $h=a_{m,t}$ put

$$
 B_{ijk}=h(m+i+j-2k),\qquad W_{ijk}=2^{q(i^2+j^2-2k^2)}B_{ijk}.
$$

**Lemma.** Whenever $h$ vanishes on positive arguments below $m$, $W$ is integral and

$$
 W_{ijk}\equiv h(m)\,\mathbf1_{i=j=k}\pmod {2^q}.
$$

Indeed, $i+j<2k$ gives a zero entry regardless of the exponent. For $i+j\ge2k$ use

$$
 2(i^2+j^2-2k^2)=(i-j)^2+(i+j)^2-4k^2.
$$

The exponent is nonnegative and vanishes precisely on the diagonal. Every other surviving entry has exponent at least $q$. One can implement $W$ with natural exponents by replacing a negative one by zero **after checking the support condition**.

The weights factor as three invertible local diagonals over the rationals, even at the zero entries. Thus they cost no ordinary geometric tensor value. The coefficient sizes grow quickly. No norm bound on an unweighted error survives automatically.

## Price and missing upper bound

Place the sites at the vertices of a unit equilateral triangle. Write $\mathcal P$ for the supremum of the ordinary complex planar functionals of ATG Theorem 1.1, and $D_d=\sum_i e_i\otimes e_i\otimes e_i$. If $h(m)=1$, the lemma gives $D_d=W+G$ with $G\in2^q\mathbb Z$ entrywise. [ATG Theorem 8.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2022-L2052) at zero denominator bits and zero real error, together with Theorem 5.8, gives

$$
 \mathcal P(B)=\mathcal P(W)\ \ge\ \tfrac32\log_2 d .
$$

An exact proof also follows from [earlier spectral theory](../preprints/euclidean-geometry.pdf). Take a positive real $z$ in place of $2^q$. The constant term of this polynomial tensor is $D_d$. The constant term of its $l$-th tensor power is $D_d^{\otimes l}$. Interpolate at $2l(d-1)^2+1$ distinct positive values, one more than the degree bound. Each evaluation is locally equivalent to $B^{\otimes l}$. The spectral sum rule gives

$$
 \tfrac32 l\log_2 d\le l\,\mathcal P(B)+\tfrac32\log_2(2l(d-1)^2+1).
$$

Divide by $l$ and let $l$ grow. This avoids assuming that spectral points are continuous in the entries. The modular proof has a separate advantage for perturbations.

**A concrete sufficient theorem.** For every odd $m>1$, find a time $t$, a permitted $d$, and a representation of the finite table $B$ for $h=a_{m,t}$ by a sum of wire networks of weighted lengths $w_\ell$ in bits, each followed by local linear maps, such that

$$
                  \sum_\ell 2^{\,2w_\ell/3}<d. \tag{1}
$$

Auxiliary sites are allowed with trivial outputs. One can replace $B$ by any array with the same vanishing below $m$ and the same entries on the plane $i+j=2k$. The direct-sum rule at the three outputs gives $\mathcal P(B)\le(3/2)\log_2\sum_\ell 2^{2w_\ell/3}$, contradicting the lower bound if the center survives. Thus a smaller iterate exists, closing both steps by induction. The zero tensor can use the empty sum.

**Limitation.** The lower bound does not use the $+1$ in the dynamics. Taking the zero completion when $h(m)=0$ shows the relaxed completion criterion is equivalent to descent. By itself it gives no new exclusion. A proof needs an independent construction from actual path identities.

A single matrix cut sees only $\log_2 d$. Full ranks on all three cuts still allow a sum of three wires of dimension $d-1$ with one fixed leg per term. Its cost certificate in (1) is $3(d-1)^{2/3}<d$ for $d\ge27$. This is the example in ATG §1.2. Thus (1) tests a different kind of upper bound from one small matrix rank.

## Mixed error, with the weights accounted for

If $W=Z+G'+E$, with $Z\in2^{-b}\mathbb Z$, $G'\in2^q\mathbb Z$, then $D_d=Z+(G+G')+E$ when $h(m)=1$. Let $\epsilon=\|E\|_F/\sqrt d$, $\alpha=\log_2(1+3\epsilon)$, $\beta=b/(b+q)$ and $\theta=1-\alpha-\beta>0$. In Theorem 8.1 the central gathering cost on this triangle is $\sqrt3\log_2 d$. Hence

$$
 \mathcal P(Z)\ge\tfrac32\log_2 d-
 \frac{(\alpha+\beta)(\sqrt3-\tfrac32)\log_2 d+
             \tfrac32 H_2(\theta,\alpha,\beta)}{\theta},
$$

where $H_2$ denotes entropy in bits. A strict network upper bound below this number suffices as above. Crucially an error $\eta$ per entry in the **raw** table can become $2^{2q(d-1)^2}\eta$ after weighting. The [cyclic construction](cyclic-transfer.md) avoids this distortion at the cost of requiring isolation on both sides.

## Generalization

For $r\ge2$ positive legs $i_1,\ldots,i_r$ and one negative leg $k$, use the argument $m+\sum i_j-rk$, dimension $d$ with $r(d-1)<m$, and exponent $\sum i_j^2-rk^2$. Cauchy–Schwarz gives equality only for constant lists. Any positive integer weights on the first legs and their sum on $k$ work by weighted strict convexity. The lower price is the half-perimeter of the placement times $\log_2 d$. The coefficients in the argument and the convex weight must match.

The [replay](../checks/diagonal.py) tests arbitrary right-hand tails, actual finite survival tables and displaced singletons. A first test for an upper bound is to try all three choices of a two-leg wire. An unrestricted third-site lookup must be paid for.
