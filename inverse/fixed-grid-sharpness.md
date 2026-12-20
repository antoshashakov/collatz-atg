# A binary extremal family at logarithmic precision

**Paper theorem.** The exponent $7/16$ of the [two-kernel bound](two-kernels.md#2-a-closed-threshold-for-binary-targets) is sharp for the general binary class at $b=q=4\log_2 N+4$, $r=N/16$. There exist arbitrarily large dyadic $N$ and binary unimodular $H$ with

$$
 H=Z+G+E,\quad \operatorname{rank} Z=N/16,\quad
 2^q Z,\ 2^{-q}G\ \text{integral},\qquad
 \|E\|_F=O(N^{7/16}).
$$

One may append zero rows. This example concerns arbitrary binary tables and imposes no Hankel constraint. It refines the [flexible-precision tensor example](volume-controls.md#3-a-sharp-power-for-general-binary-matrices), where $q$ could be much larger. The shared starting arguments in the Collatz table remain available for further improvement.

[Integer replay](fixed_grid.py) · [Certificate](fixed_grid.json) · [Report](handoffs/fixed-grid.json)

## 1. A small rank-nine matrix

Number rows and columns $0,\ldots,15$ cyclically. Let $P$ be the matrix of the 16 relations

$$
 x_{i+7}-x_i-\sum_{t=1}^4 a_{i\bmod4,t}x_{i+t},\qquad
 a=\begin{pmatrix}
 -2&0&1&1\\
 0&0&-1&1\\
 0&1&0&-1\\
 -1&1&1&-1
 \end{pmatrix},
$$

putting the relation with leading term $x_{i+7}$ in row $i+7$. Then $P$ has diagonal one. For a nonzero off-diagonal at $(i,j)$ the ordinary differences satisfy $3\le i-j\le7$ or $9\le j-i\le13$.

The rank is nine. To verify, start with seven independent initial values and advance four times by these recurrences. The resulting map on the seven consecutive registers is

$$
 B:(x_0,\ldots,x_6)\longmapsto
       (x_4,x_5,x_6,x_7,x_8,x_9,x_{10}).
$$

Direct integer multiplication gives $B^4=I_7$. The [replay](fixed_grid.py) verifies this identity one basis vector at a time. Thus the free seven initial values extend periodically and the first nine forward recurrences determine all other coordinates. The gap of three below the diagonal will suppress the real perturbation.

## 2. A completion with individually measured dyadic costs

Take $N=2^K$ for an even integer $K$ tending to infinity, $w=K/2$, $q=8w+4$. First build a square chunk of size $9\cdot2^s$ for even $32\le s\le K$. Choose eight integers $\ell_i$ summing to $s$ and differing by at most one. Put $h_i=2^{\ell_i}$ and $n=\prod_i(h_i-1)$.

Use the [binary dot-product construction](volume-controls.md#3-a-sharp-power-for-general-binary-matrices) with eight slots. More explicitly, $W_i$ acts in slot $i$ by the binary dot-product matrix on nonzero vectors of $\mathbb F_2^{\ell_i}$ and as the identity elsewhere. Set $R_j=W_1\cdots W_j$, $L_i=R_i^{-1}$ for $0\le i,j\le8$ and stack the $L_i$ vertically and the $R_j$ horizontally to form $L,R$. The $9n$ by $9n$ matrix $H^*$ with blocks $L_iR_j$ for $i\le j$ and zero otherwise is binary unimodular. The completion $LR$ costs

$$
 \|H^*-LR\|_F^2=
 n\sum_{i>j}\prod_{j<t\le i}\frac{4(h_t-1)}{h_t^2}
 \le288\cdot2^{7s/8}.
$$

In the inequality each product is bounded by $4/2^{\lfloor s/8\rfloor}$.

**Change of basis.** Identify vectors with nonempty subsets of the $\ell_i$ positions. In a slot let $Q_{US}=\mathbf1_{S\subseteq U}$, $D_{SS}=(-2)^{|S|-1}$. Then

$$
 W=QDQ^\top,\qquad
 (Q^{-1})_{US}=(-1)^{|U|-|S|}\mathbf1_{S\subseteq U}.
$$

Indeed summing $(-2)^{|S|-1}$ over nonempty subsets of the intersection gives its cardinality modulo two. The inverse is inclusion-exclusion.

Put $V=\bigotimes Q_i$. Denote column $\alpha$ of $LV$ by $l_\alpha$ and row $\alpha$ of $V^{-1}R$ by $r_\alpha$. The index $\alpha$ specifies eight nonempty subsets. Let $a_\alpha$ be their total cardinality and $d_\alpha=a_\alpha-8$. Then

$$
 2^{d_\alpha}l_\alpha,\quad r_\alpha
 \quad\text{are integral},\qquad
 \|l_\alpha\|^2\le9\cdot2^{s-a_\alpha},\quad
 \|r_\alpha\|^2\le9\cdot2^{s+a_\alpha-16}. \tag{1}
$$

In an individual slot of size $\ell$ and subset size $v$, the columns in question come from $Q$ or $Q^{-\top}D^{-1}$. Their squared norms are $2^{\ell-v}$ and $(2^v-1)4^{1-v}\le2^{\ell-v}$. The rows come from $Q^{-1}$ or $DQ^\top$ with squared norms $2^v-1$ and $2^{\ell+v-2}$. Multiply across slots and sum the nine blocks. The varying denominator cost in (1) is important.

## 3. Groups of sixteen and the two errors

Keep indices having no full subset in any slot. The complement involution pairs them, and paired denominator exponents add to $s-16=2\mu$, where $\mu=s/2-8$. Classify pairs by the smaller exponent. In each class form groups of eight pairs, leaving at most seven pairs unused. Order the 16 indices in a group so all even positions have the smaller exponent and all odd ones the larger. Call these $d_i$ for $0\le i<16$. Thus $d_i=d_j$ for equal parity, and $d_i+d_j=2\mu$ for opposite parity.

For each group replace its identity matrix between $LV$ and $V^{-1}R$ by

$$
 M_{ij}=\epsilon_i\epsilon_j\,2^{z_j-z_i}P_{ij},\qquad
 z_i=iw+(d_0-d_i)/2 .
$$

The $\epsilon_i$ are independent signs for now. All $z_i$ are integers, and this conjugation keeps rank nine. Leave all ungrouped indices unchanged. Let $Z$ be the resulting product on this block. Use $G$ to cancel **exactly** the strictly upper entries of the inserted matrices after multiplication by $LV$ and $V^{-1}R$. These upper and lower positions refer to the 16-dimensional matrices.

**Divisibility.** Since $\mu\le w-8$, for every upper nonzero entry with $j-i\ge9$,

$$
 z_j-z_i-d_i\ge
 \begin{cases}
 9w-\mu,& j-i\text{ odd},\\
 10w-2\mu,& j-i\text{ even}
 \end{cases}
 \ \ge q .
$$

This proves $2^{-q}G$ integral by (1). For each lower nonzero entry with $i-j\le7$ we have $z_i-z_j+d_i\le7w+\mu$ for opposite parity, and at most $6w+2\mu$ for equal parity. These bounds are at most $q$. The diagonal and untouched terms have denominator exponent at most $s-8\le q$. Hence $2^q Z$ is integral.

**Real size.** Each lower entry contributes the outer product $M_{ij}l_i r_j$. By (1) its norm is at most

$$
 18\cdot2^{s-8+(d_j-d_i)/2+z_j-z_i}
    =18\cdot2^{s-8-(i-j)w}
    \le18\cdot2^{s-8-3w}.
$$

The signs $\epsilon_i\epsilon_j$ of distinct lower positions are pairwise orthogonal in expectation because their unordered pairs differ. Thus the expected squared norm of the sum is bounded by $16n\cdot18^2\,2^{2s-16-6w}\le1$ using $s\le K=2w$. Some sign assignment therefore meets that bound. The signs can also be chosen successively by the method of conditional expectations. The full residual squared norm on this block is at most $2\|H^*-LR\|_F^2+2$.

## 4. Exact rank budget and dyadic dimensions

Put $\Delta=2^s-n$. The number of indices with at least one full subset is
$n-\prod_i(h_i-2)\le\Delta$. This follows by comparing the two consecutive increments of the product as all eight factors increase by one. Grouping leaves at most $16(s+1)$ additional indices, so the number $u$ ungrouped is at most $\Delta+16(s+1)$. Also
$\Delta\ge 2^{s-\lfloor s/8\rfloor}$ by losing just the empty subset in a smallest slot. In particular $7u\le9\Delta$ for $s\ge32$.

The rank inside the $9n$ block is $(9n+7u)/16\le9\cdot2^s/16$ since $LV$ and $V^{-1}R$ have full inner rank. Pad by $9\Delta$ identity coordinates. The rank shortfall $(9\Delta-7u)/16$ is a nonnegative integer and can be supplied by this padding. Put the rest into $E$. The cost is $O(2^{7s/8})$ since $\Delta\le8\cdot2^s/2^{\lfloor s/8\rfloor}$.

Expand $\lfloor N/9\rfloor$ in base four. Use one chunk of size $9\cdot2^s$ per digit unit for even $s\ge32$. The remaining dimension is a nonnegative multiple of 16 bounded by an absolute constant. Use an identity block there, retaining one sixteenth in $Z$. The squared costs form a geometric sum $O(N^{7/8})$, proving the claim.

## 5. Consequence for the research target

A uniform criterion at this precision permitting a larger exponent needs extra structure beyond binary values and full rank over every field. The same limitation applies to any argument counting only the dimensions of these two kernel lattices and the matrix grid. The [local overlap controls](volume-controls.md#2-exact-overlapping-controls-at-one-scale) reach order $\sqrt N$, leaving a gap for arguments that exploit translations in $H_X(f)$. The missing constructive input on actual labels is still an upper bound passing the [defect test](two-kernels.md#4-exact-task-left), which would reach the appropriate [Lean endpoint](../lean/ATG/Targets.lean).
