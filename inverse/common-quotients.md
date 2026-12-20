# The two incoming branches share a trit quotient

**Scope.** A negative test for one proposed way of proving the upper estimate in [the two-branch paper target](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a3364890cb). The following calculation is a paper proof. It concerns congruence prices before any order or first-arrival conditions are added.

## Route and missing theorem

Use the shortcut map, $N=2^j$ and $p(q)=10021+13122q$. Take an odd $m>1$ prime to three, $m^{512}\le N$, whose next $5j$ shortcut values all stay at least $m$. For $2\le e\le13$ with $2^em\equiv4\bmod9$, put $b=(2^em-1)/3$, $c=4b+1$. Let $U$ count starts $p(q)<N$, $q\ge0$, whose first arrival at $m$ at time $4.8j<t\le4.84j$ uses $b$ as last odd predecessor and whose earlier values all exceed $m$. Let $V$ be the analogous count from $4p(q')+1<N$ with predecessor $c$. The two choices of $q,q'$ and clocks are independent.

The campaign asks for $\max_{m,e}\min(U,V)=o(N)$ on unbounded scales. In the [prescribed-target and arrival-time reduction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a3364890cb), a least failed odd unit supplies a permanent root and two off-cycle entry branches of positive normalized mass. Thus the proposed upper would forbid both types of failure under those inputs. The [limiting formulation](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a77b5099d4) and [fixed-depth obstruction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3dc4e31dca) locate the hard part at fixed roots. No such upper estimate is proved here.

## Proposed transfer and exact price

The [BSD common quotient](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L705-L732) suggests measuring the index of simultaneous evaluations on one lattice of sections. Distinct branches could help if they imposed independent restrictions on the same source. In the affine calculation below the evaluation constraints are nested.

For any nonempty reverse gap word of depth $k$ write $s_i$ for the prefix sums and $s=s_k$. It lifts $y$ to

$$
 x=\frac{2^s y-A}{3^k},\qquad
 A=\sum_{i=1}^k 3^{i-1}2^{s-s_i}.
$$

For a finite nonempty family of legal words at the same $y$, test the integral homogeneous forms $\ell_w(u,v)=2^{s_w}u-A_w v$ on $\mathbb Z^2$. Legality gives

$$
 \ell_w(u,v)\equiv2^{s_w}(u-yv)\pmod{3^{k_w}}.
$$

Therefore simultaneous trit vanishing has index $3^{\max_w k_w}$. The map $(u,v)\mapsto u-yv$ is onto. Adding the tests $\ell_w(u,v)\equiv0\bmod 2^{s_w}$ costs exactly $2^{\max_w s_w}$ since each $A_w$ is odd. Jointly the index is the product of the two maxima, as $(u,v)\mapsto(u-yv,v)$ is unimodular. The binary tests are extra lattice tests, not a condition asserting the actual lift numerator is divisible by $2^s$.

The two last predecessors are obtained by the one-gap forms at $e$ and $e+2$. Composing the longer paths through them still gives words at the same root $m$. Applying the calculation before this composition in the coordinate $b$ gives the same shared trit quotient, since $c=4b+1$ has unit slope at three. The independent *starts* must not be silently identified. This calculation is solely for the shared terminal evaluation space.

For instance $m=5$, $e=3$ gives $b=13$, $c=53$ and trit index 3, even though the simultaneous vanishing conditions are written twice. The future guard fails since $T^2(5)=4$. The congruences survive unchanged. A determinant argument using a separate trit cost for every word overcounts before it has addressed this guard. A viable upper still has to exploit the actual time order, the first arrival and the positive boundary. [The moving-filter control](moving-review.md) gives another instance in which keeping terminal labels matters.
