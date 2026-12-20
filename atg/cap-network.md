# A uniformly small set of states for every capped history

[Code](cap_network.py) · [Finite certificate](cap-network.json) · [Report](handoffs/cap-network.json) · [Digit network](aligned-network.md) · [Sliding matrix](../rigidity/hankel-windows.md)

**Paper theorem.** Write $T(2u)=u,\ T(2u+1)=3u+2$ and stop on the first exit from $[1,L]$. Let $r=\lfloor\log_2 L\rfloor+1$, $q=2^r$, $\gamma=\log_3 2$ and $\rho=H_2(\gamma)=0.94995552\ldots$. Here $H_2$ is binary entropy in bits. Define

$$
 K=r(1+\lceil\log_2 r\rceil),\qquad
 M(L)=L^\rho 2^{-r^{1/3}/64}.
$$

There is a set $A_L\subset[1,L]$ such that the following claims hold simultaneously.

* Every positive input in the box hits $A_L$ or exits in at most $K$ shortcuts.
* $A_L$ and its exact first-return graph can be constructed in $O(M(L))$ bit operations in a random-access model with logarithmic cost for addresses. The graph determines both finite labels on **every** start, with a further $O(\operatorname{poly}(r))$ cost per queried label. Writing out all $L$ answers would of course take at least $L$ bits.
* Let $P_L$ have entry 1 in row $x$, column $Tx$ for each internal edge, and zero elsewhere. For **every** $u\ge K$, the nonzero columns of $P_L^u$ lie in a single set of size $O(M(L))$. In particular its rank over any field is $O(M(L))$. This allows arbitrary merging, branching of inverse histories and repetitions.
* For every dyadic $X\ge512$, the graph at $L=3X$ decides whether the actual matrix of the exit-or-reach-1 label has rank 1 or full column rank. The decision takes $O(M(3X))$ bit operations. The graph may still contain a nontrivial cycle. We do not prove that it is acyclic away from the known cycle for arbitrarily large $X$.

The estimates are asymptotic. In particular the factor $2^{-r^{1/3}/64}$ alone says little at the small caps used for replay.

## 1. What information has to be retained

For any width parameter $J\ge0$ integral, let $s_i(x)$ count odd inputs among $x,Tx,\ldots,T^{i-1}x$. Use the following union for $A_L$. A state in it will be called an anchor.

1. Include $1\le x\le\min(L,4r)$.
2. Among starts with **all** $r+1$ states from date 0 through date $r$ in $(4r,L]$, include those satisfying $2\cdot3^{s_r(x)}\ge 2^J x$.
3. Among the same starts, also include those satisfying $2^{J+1}T^i x\ge q$ for **every** $0\le i\le r$.

The counting theorem takes $J=\lfloor r^{1/3}/16\rfloor$. The hitting claim is valid for every $J$.

Suppose a path avoids the union and stays in the box through date $K$. Put $x_t=T^t x$, $j_t=\log_2(q/x_t)\in(0,r]$. Every block of length $i\le r$ on this path satisfies

$$
 x_{t+i}=x_t\,\frac{3^{s_i(x_t)}}{2^i} C_{t,i},\qquad
 C_{t,i}=\prod_{\substack{0\le h<i\\x_{t+h}\ \mathrm{odd}}}
           (1+1/(3x_{t+h})),\qquad
 1\le C_{t,i}\le e^{1/12}<2 .
$$

The second test failed. In particular whenever $t+r\le K$,

$$
 x_{t+r}<2^J x_t^2/q,\qquad
 j_{t+r}-J>2(j_t-J). \tag{1}
$$

If some $j_t>J+1$ for $0\le t\le r$, iterate (1) $\lceil\log_2 r\rceil$ times, ending by date $K$. The result would exceed $r$. Hence every $j_t$ for $0\le t\le r$ is at most $J+1$. Then the third test includes $x$, a contradiction. The key change from a constant contraction is the square $x_t^2/q$. It makes a logarithmic height deficit double in one block.

## 2. How to enumerate both large sets

Let $\lambda=\log_2(\gamma/(1-\gamma))$. A length-$m$ word with $s$ ones has mass

$$
 2^{-\rho m+\lambda(s-\gamma m)}
$$

under independent Bernoulli bits of parameter $\gamma$. This is just a way of counting binary words. No probability assumption on a positive orbit will enter. The inequalities $3/5<\gamma<7/11$ follow from $2^5>3^3$ and $2^{11}<3^7$. They imply $1/2<\lambda<\rho$ and $\gamma(1-\gamma)>2/9$.

Parity words of length $m$ distinguish $x\in[0,2^m)$. One can construct each possible $x$ while generating the word. After $i$ bits let $u$ be the residue already chosen, $z=T^iu$, and $s$ the odd count. Choose the next digit $b$ of $u$ so that $z+3^sb$ has precisely the requested parity. The new residue is $u+2^ib$ and the new state is $T(z+3^sb)$. This is the [digit update](aligned-network.md) with $T(0)=0$ only as an auxiliary convention. The uniqueness follows from oddness of $3^s$. Computations in the search trees use $O(r)$-bit integers.

### Second test

In the octave $2^{m-1}\le x<2^m$, $1\le m\le r$, the test requires

$$
 2\cdot3^{s_m(x)+r-m}\ge 2^{J+m-1},\qquad
 s_m(x)-\gamma m\ge\gamma(J-2)-(r-m).
$$

The number of candidate words in that octave is at most
$2^{\rho m+\lambda(r-m)-\lambda\gamma(J-2)}$ by the mass formula. Summing over $m$ gives $O(2^{\rho r-\lambda\gamma J})$, since $\lambda<\rho$. Generate a prefix of length $i$ only if putting ones in every remaining position could meet the first inequality. Each retained prefix extends to a candidate, so the number of tree operations costs at most another polynomial in $r$. Check the exact start, cap and final score for each candidate.

### Third test

If all $r+1$ states stay in the specified strip, their ratios to $x$ are between $2^{-(J+1)}$ and $2^{J+1}$. Thus $2^{-(J+2)}\le3^{s_i(x)}2^{-i}\le2^{J+2}$ for every $i\le r$. Use these integer comparisons to prune the second search tree. In particular all surviving prefixes satisfy

$$
 |s_i-\gamma i|\le B,\qquad B=J+2 .
$$

Put $m_0=36B^2$. For a centered sum $Z$ of $m_0$ independent Bernoulli bits with parameter $\gamma$, let $v=\gamma(1-\gamma)$. Independence gives
$\mathbb EZ^2=m_0 v>8 B^2$ and
$\mathbb EZ^4\le m_0 v+3(m_0v)^2\le4(m_0v)^2$.
Splitting the second moment at $Z^2=\mathbb EZ^2/2$ and using Cauchy–Schwarz gives $\Pr(|Z|>2B)\ge1/16$. Every complete disjoint block in a retained prefix must have centered increment of magnitude at most $2B$. Therefore the number of prefixes of length $i$ is bounded by

$$
 2^{\rho i+\lambda B}(15/16)^{\lfloor i/m_0\rfloor}. \tag{2}
$$

Sum (2) up to $i=r$ by replacing the floor with $i/m_0-1$ and using a geometric series. Check the full third test on each leaf.

### Size including construction costs

For $J=\lfloor r^{1/3}/16\rfloor$ the negative coefficient of $r^{1/3}$ in the base-two logarithm of the second-test count is $\lambda\gamma/16>1/64$. For (2) the saving coefficient tends to

$$
 \frac{256}{36}\log_2(16/15)-\frac{\lambda}{16}>\frac1{64}.
$$

There is a strict margin in both cases for every fixed polynomial factor in $r$. The first set costs only $O(r)$ states. This proves the asserted enumeration bound, including deterministic sorting, arithmetic and duplicate removal. No table of size $2^r$ is needed for enumeration. The independent checker deliberately scans that range at small caps.

## 3. Computing labels and powers

For each anchor take one step and then follow the path to the next anchor or exit. Record the destination and the exact number of shortcuts, at most $K+1$ in all. This uses polynomial overhead per anchor with sorted membership tests. On a path to exit set $(b_L,c_L)=(0,1)$. On a path to 1 set $(1,1)$. On any other cycle in the compressed graph use $(1,0)$. Propagate these values back to every anchor in the corresponding component. The cycle through 1 is internal when $L\ge2$, as assumed here. The data structure can now answer any queried start by the first hitting rule. Every transition between two anchors expands to the original finite path. An actual cycle hits an anchor, and a closed compressed path expands to a closed actual path. No timeout is interpreted as evidence of escape.

For a surviving input at date $u\ge K$, apply the hitting rule starting at $u-K$. There is some anchor on this last part of the history. Therefore the union of possible terminal states over **all** $u\ge K$ is contained in

$$
 \mathcal R=\{T^j a:a\in A_L,\ 0\le j\le K,\,
                         T^i a\le L\ (0\le i\le j)\}.
$$

Even $(K+1)|A_L|$ is $O(M(L))$ by the strict margins above. The rows of $P_L^u$ are unit vectors at the surviving terminal states and zero at exits. Distinct nonzero columns have disjoint supports. This proves the rank claim. An absorbing exit column adds at most one. Every injective confined path has length at most $K+|\mathcal R|$ up to the choice of counting dates or transitions.

### Exact relation to the cycle matrix

This finite rank criterion was also obtained independently in [Ullrich, n-91f8969536](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-91f8969536). That argument proves the stronger equivalence of dependence, constancy through $2X$, and equality of the first two columns for general internal labels. Here a direct two-witness proof suffices for the cycle bit.

Take $X\ge512$ dyadic, $N=X/32$, $L=3X$, and $H_X(c_L)=(c_L(t+j))_{X\le t<2X,\ 0\le j<N}$. Over every field,

$$
 \operatorname{rank}H_X(c_L)=
 \begin{cases}
 1 & \text{if no cycle disjoint from 1 lies in the box},\\
 N & \text{otherwise}.
 \end{cases} \tag{3}
$$

In the first case all entries are 1. In the second take the minimum $m$ on such a cycle. It is odd by minimality. It is prime to 3 because the cycle has an odd departure, its image is 2 modulo 3, and the shortcut preserves the property of being prime to 3. Also $m<2X$ since $Tm\le3X$. Choose $a\ge0$ with $z=2^a m\in[X,2X)$. If $z<X+N-1$, instead take
$w=2^a Tm=(3z+2^a)/2$. Then $3X/2<w<(5/3)(33/32)X<2X$ using $m\ge3$. In either case the chosen unit lies in $[X+N-1,2X)$ and its path stays in the cap until it reaches that cycle. The known unit $5X/4$ reaches 1 inside the cap. Apply the [full-column-rank theorem](../rigidity/hankel-windows.md#1-the-local-lemma). This proves (3) at each single dyadic scale.

The short graph now decides which rank occurs **without reading the matrix**. The open step is to prove that the first line of (3) applies for arbitrarily large dyadic $X$. Then any fixed nontrivial cycle would eventually fit and contradict (3), giving **noNontrivialCycle** after restoring the omitted even steps. For **noDivergentOrbit**, the parallel [finite target](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps) needs some $L\ge3X$ at each of unboundedly many dyadic $X$ making $H_X(b_L)$ deficient. Its cap cannot be limited to a fixed multiple of $X$.

## 4. What this costs in tensor geometry

For $u\ge K$, the input-output kernel with rows $(t,j,k)$ recording the state of $t+j+k$ at time $u$ or an exit, and columns the final states, admits one exact wire of size $|\mathcal R|+1$. Fix the inputs to be positive sums in the box. The source places **all three input indices together** and outputs the corresponding column label. The terminal computes its own bit. Each wire has price at most $\rho\log_2 L-r^{1/3}/64+O(1)$ at unit distance by [ATG §§3–4](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L583-L909). All entries are integral, and repeating this exact factorization creates no modular or norm error.

In the [three-site question](../rigidity/hankel-tensor.md), $t$, $j$ and $k$ are separate. The remaining problem is to prepare the column label at those sites with total price below the cyclic sum. A common small output alphabet does not supply that preparation. In particular, a large advance time can make the image rank of the state kernel tiny while the overlapping Hankel matrix of a terminal bit still has full rank.

## 5. Tests and attribution

Run `python atg/cap_network.py` from the repository root. The [record](cap-network.json) checks 18 cap, map and width combinations. Each compares the pruned trees to a scan, reconstructs the labels at every start, tests the first-return bound, and checks all terminal columns at time $K$. The following subset uses $J=3$, a free parameter for the hitting assertion. The asymptotic rule gives $J=0$ at these small sizes and is separately replayed.

| Addend | $L$ | Anchors | Maximum initial delay | Surviving image rank at $K$ | $H_X(c_L)$ rank over $\mathbb F_2$ | $H_X(b_L)$ rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $+1$ | 12288 | 1407 | 31 | 44 | 1 | 128 |
| $-1$ | 12288 | 1387 | 34 | 15 | 128 | 128 |
| $+5$ | 12288 | 1462 | 29 | 69 | 128 | 128 |

The same construction works for both signed controls. At internal states above $4r$ their multiplicative correction lies between $1/2$ and $2$, using $(1-1/(12r))^r\ge11/12$ for the negative shift and $e^{5/12}<2$ for $+5$. The parity update still has odd coefficient. A forced stop at 5 for the $+1$ cycle bit is already an anchor at the tested sizes. It gives rank 128 at $L=12288$. These tests isolate the missing use of the true return edges and the positive unit shift.

The binary parametrization goes back to [Terras (1976)](https://doi.org/10.4064/aa-30-3-241-252). [Barina (2025), §§3–4](https://doi.org/10.1007/s11227-025-07337-0) describes binary and ternary sieves and concurrent evaluation for ordinary verification. The cap problem here permits exits and keeps their outcomes separate from the outcomes at cycles. In particular the cost claim is for a finite graph problem with a specified cap. No running-time estimate is claimed for proving that all starts below $L$ reach 1 when arbitrarily high excursions are allowed.

[Ullrich, S46](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-e7c965236e) already gives the stretched-exponential saving for the length of a single injective confined path. Its Bernoulli strip estimate and obstruction for a real path model are relevant here. The extensions addressed here are a common enumerable set hit within $O(r\log r)$ clocks, even with repeats, the simultaneous bound on all terminal images, and the resulting exact finite data structure. The proof uses the nonlinear contraction (1) to make a uniform hitting statement. We make no broader priority or Lean verification claim.
