# How far can a determinant test go?

**Three controls.** The actual stay label already rules out a direct implication from the copied-column upper estimate. Even two unit colours, a positive density of each colour and all internal shortcut equations at one scale allow error $O(\sqrt N)$. Finally an explicit binary tensor construction attains the power $3/7$ for unrestricted full-rank matrices with flexible dyadic precision. These are different statements with different domains.

[Thresholds](mixed-volume.md) · [Two kernels](two-kernels.md) · [Exact code](volume.py) · [Certificate](volume.json) · [Local report](handoffs/volume-overlap.json) · [Tensor report](handoffs/volume-sharpness.json)

## 1. An obstruction on the actual finite labels

Use dyadic $X=2^k$, $N=X/32$, and $L=\lfloor X^{3/2}\rfloor$ for sufficiently large $k$. The actual stay bit $b_L$ has both colours on units in $[X+N-1,2X)$. The input $3X/2-1$ has $k-1$ successive odd shortcuts ending at $3^k-1>L$, while $5X/4$ reaches one within the cap. The [local Hankel theorem](../rigidity/hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps) gives full rank over every field.

Nevertheless the [copied-column construction](../research/anchors.md#1-a-rank-budget-on-all-phases-at-once) gives $r\le N/16$, $G=0$, $b=0$ and $\eta=O(N/k^{1/4})$ on these same matrices under its cited synchronization estimate. Thus even with the specific choice of representatives, this error estimate alone cannot force a defect. The high-cap case beyond $3^k-1$ remains open. This control concerns the stay bit.

For comparison, the label avoiding 5 in the positive $3x+1$ map has a fixed defect at 5. Both colours persist at large units by doubling, and full rank holds on late windows by the finite-defect version of the same local theorem. The same copied-column estimate holds under the synchronization input with $s=k-3$ steps. Every intermediate start before that comparison is at least $X/2^s=8$, and a length-$X$ interval is a union of complete periods modulo $2^s$. An argument using the equations only above a fixed cutoff cannot discard this example.

## 2. Exact overlapping controls at one scale

The following assignments satisfy $f(y)=f(Ty)$ for **all** $1\le y\le3X$, with values assigned at first exits as well. They need no synchronization result. They are controls for the local equations, with a chosen colouring of exits. The actual stay and cycle bits prescribe their own colours at exits.

Let $S$ be any nonempty subset of

$$
 \{u:3X/2<u<2X,\quad u\equiv7\pmod {12}\}.
$$

Colour $u,T(u),T^2(u)$ zero for $u\in S$, and every other positive integer one. The odd integer $u\equiv1\bmod 3$ has no odd preimage. Its even preimage exceeds $3X$. The integer $v=T(u)$ is odd, $9X/4<v\le3X$, and its only preimage in the cap is $u$. Also $T(v)>3X$ has unique preimage $v$ in the cap. This proves every required equality, including at the source of the exit edge. There are both unit colours in the central interval and the value at one is one. The [local theorem](../rigidity/hankel-windows.md#1-the-local-lemma) therefore gives column rank $N$ over every field. Only $u$ itself appears among the sampled arguments of $H_X$.

### A single exception

With one $u$, write $H_X=\mathbf 1-P$ for the all-ones matrix minus $N$ distinct unit columns of a partial permutation matrix. Each column has one deleted entry and these lie on one anti-diagonal. The rank-one all-ones choice gives $\eta^2=N$. At rank $r=N/16$, replace each block of 16 columns by its mean. The difference from each mean has squared norm $15/16$, so $\eta^2=N-r$ exactly. This is also the optimal real squared error at that rank since $H_X^\top H_X=I+(X-2)\mathbf 1$.

The mean matrix has denominator 16. Add an arbitrary multiple of $2^q$ of the all-ones matrix to it and subtract the same matrix through $G$. The rank stays at most $r$ by the repeated columns. This is a genuine dyadic example with an unbounded divisible correction, even with $q\gg\log N$.

### A positive density of exceptions

Use all admissible $u$. There are $X/24+O(1)$ zeros, so both colours have positive proportions bounded away from zero. At dyadic $N\ge256$, partition the offsets into blocks of width at most 768. Inside each block and each class modulo 12 copy the first column of that class. There are at most $12\lceil N/768\rceil\le N/16$ representatives. Two offsets in a class differ by $12d$ with $0\le d\le63$. Their zeros differ only at the two ends of the progression, by at most $2d$ positions. Thus $b=0,G=0,\eta^2\le126N$.

These controls forbid any lower bound growing faster than $\sqrt N$ uniformly from local invariance, both unit witnesses and even a positive density of both colours. They do not give one fixed bad input on all scales. That distinction leaves room for a theorem using the global trajectories or the prescribed terminal condition.

## 3. A sharp power for general binary matrices

We construct binary $H$ of full column rank over **all** fields admitting

$$
 H=Z+G+E,\qquad r=N/16,\quad b=q\ge4\log_2 N+4,\quad
 2^b Z\ \text{integral},\quad 2^{-q}G\ \text{integral},\qquad
 \eta=O(N^{3/7}).
$$

The matrices can have dyadic $N$ and $32N$ rows by adjoining zero rows. There is no assertion of Hankel structure in this section. This sharpness example allows $q$ to grow much faster than $\log N$. The stronger fixed-precision test in [the two-kernel paper](two-kernels.md#2-a-closed-threshold-for-binary-targets) has its own [sharp example](fixed-grid-sharpness.md).

### A binary completion of rank one eighth

Let $h=2^\ell$, $\ell\ge2$, $p=h-1$, $n=p^7$. Index a binary $p$ by $p$ matrix $W$ by the nonzero vectors in $\mathbb F_2^\ell$ and put $W_{uv}=u\cdot v\bmod2$ as an integer bit. If $K_{uv}=(-1)^{u\cdot v}$, then $W^{-1}=-2K^\top/h$ by summation on a binary hyperplane. Its squared Frobenius norm is $4p^2/h^2$.

Let $W_a$ act by $W$ in slot $a$ of the tensor product of seven $p$-dimensional spaces, and by the identity in all other slots. Set $R_j=W_1\cdots W_j$, $L_i=R_i^{-1}$ for $0\le i,j\le7$, with empty product $I_n$. Stack the $L_i$ vertically into $L$ and the $R_j$ horizontally into $R$. Put

$$
 H^*_{ij}=\begin{cases}L_i R_j&i\le j,\\0&i>j,\end{cases}
 \qquad U^*=LR .
$$

The upper blocks are products on distinct slots, hence binary. The diagonal blocks are identities, so $\det H^*=1$. The completion $U^*$ has rank $n$, $R$ is integral, and $2^cL$ is integral for $c=7(\ell-1)$. By multiplicativity of the Frobenius norm on tensor products,

$$
 \|H^*-U^*\|_F^2=n\sum_{a=1}^7(8-a)\left(\frac{4p}{h^2}\right)^a
                 =O(n/h).
 \tag{1}
$$

### Removing nearly half the remaining rank by large dyadic multiples

Use two copies, with $L'=L\oplus L$, $R'=R\oplus R$. The shared dimension is $2n$. Work first on the first $s=2n-1$ coordinates in this space. Form the cyclic sequence of vectors in $\mathbb Z^n$

$$
 v_0,\ldots,v_{s-1}=e_0,\ldots,e_{n-1},
   e_0-e_1,e_1-e_2,\ldots,e_{n-2}-e_{n-1}.
$$

Any $n$ consecutive cyclic vectors are an integer basis. In a block beginning at $e_j$ the last $n-j$ coordinate vectors and the first $j$ successive differences give all coordinates. In a block beginning at $e_j-e_{j+1}$ the differences from there to the end and $e_0,\ldots,e_j$ do the same. In both cases these are the oriented edges of a tree rooted at an extra vertex, with the coordinate vectors joining that vertex to their indices.

For each $j$ choose the integer functional $\ell_j$ with $\ell_j(v_j)=1$ and $\ell_j(v_{j-a})=0$ for $1\le a<n$, indexing cyclically. Put $P_{ij}=\ell_j(v_i)$. Each entry belongs to $\{0,1,-1\}$, since deleting the distinguished tree edge defines a cut and every edge has signed crossing number in that set. The matrix has rank at most $n$ by construction and at least $n$ by its leading triangular block. Its diagonal is one. If $i>j$ and $P_{ij}\ne0$, then $i-j\le n-1$. If $i<j$ and $P_{ij}\ne0$, then $j-i\ge n$.

Take $w=2c$ and conjugate by powers of two, $M_{ij}=2^{(j-i)w}P_{ij}$. Decompose $M=I+A+B$ with $A$ strictly upper, $B$ strictly lower. We have

* $2^{-nw}A$ integral and $2^{(n-1)w}B$ integral,
* $\|B\|_F\le\sqrt{2n}\,2^{-w}/\sqrt{1-2^{-2w}}$ by a geometric sum in each row,
* $\|B\|_{\rm op}\le 2^{-w}/(1-2^{-w})$ by bounding the maximum absolute row and column sums.

Now choose

$$
 \begin{aligned}
 Z_0&=L'(M\oplus1)R',\\
 G_0&=-L'(A\oplus0)R',\\
 E_0&=(H^*-U^*)\oplus(H^*-U^*)-L'(B\oplus0)R'.
 \end{aligned}
$$

These sum to $H^*\oplus H^*$. The rank of $Z_0$ is $n+1$ since $L'$ and $R'$ contain identity blocks. The common exponent is

$$
 b=(n-1)w+c=(2n-1)c=nw-c=q.
$$

This covers every entry of $Z_0$ and $G_0$ in the required directions. The large real terms in $G_0$ cancel exactly. For the small part, $\|L'\|_F^2\le16n$ and $\|R'\|_F^2\le16n^2$, so

$$
 \|L'(B\oplus0)R'\|_F\le32n^{3/2}2^{-w}=O(n^{-1/2})
$$

since $2^c=(h/2)^7\ge n/128$. Together with (1) this costs $O(n/h)$ squared error.

Finally take $N=16h^7$, padding the binary target with $16(h^7-n)$ identity coordinates. Supply $h^7-n-1$ of these through $Z$, the remainder through $E$, and use zero $G$ there. This gives rank exactly $h^7=N/16$ at additional squared cost $15(h^7-n)+1=O(h^6)$. Thus $\eta=O(h^3)=O(N^{3/7})$. This proves the claimed limitation for general binary matrices and flexible precision.

### The regime of large $q$ and smaller $b$

Use a single copy of the first construction with 15 tensor slots and 16 block rows. It gives $n=(h-1)^{15}$, rank $n$, $G=0$, $b=15(\ell-1)$ and squared error $O(n/h)$. Pad to $N=16h^{15}$, keeping $h^{15}-n$ padding coordinates in $Z$. This gives $\eta=O(N^{7/15})$, while $q$ can be chosen arbitrarily large. It matches the exponent for $b=o(q)$, $q/\log N\to\infty$.

## 4. How to use these tests

Run `python inverse/volume.py --check` from the repository root. The replay includes the positive-shift finite labels, an actual $3x-1$ cycle control and a $3x+5$ modular colour. It checks the local exit-colouring equalities, a half-integral extremizer, a rational odd denominator and cancellation against large multiples of two. A reduced two-slot instance multiplies the tensor factors explicitly. The seven-slot checks evaluate exact formulas without forming the large array.

The practical target remains an upper construction on the actual [cycle or stay tables](../lean/ATG/Targets.lean). Any proposed relaxation beyond $\sqrt N$ needs a genuinely global constraint to pass §2. Conversely §3 supplies a reason to exploit the shared starting argument in $f(n+j)$ if seeking even the power $1/2$ with large dyadic denominators. Counts of rows, rank over every field and the range of entries alone are insufficient.
