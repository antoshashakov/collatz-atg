# The sharp precision budget for a matrix cut

**Status · paper proof with exact finite replays.** This note determines when two different types of error can lower the rank of an identity matrix. It also gives a construction that works with *any* number of binary rows, including genuine orbit labels. [The Collatz application](affine-detector.md) needs another theorem about those labels. No escaping orbit or nontrivial cycle is excluded by the rank calculation alone.

OpenAI’s [Arithmetic tensor geometry, Theorem 2.1 and proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L522) gives the mixed-error lower bound by expanding a minor. The [example following the high-precision theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1483-L1512) constructs a rank-one approximation using a geometric progression. Adjacent independent rows are familiar from [Vaddi and Rajan, Lemma 3](https://arxiv.org/pdf/1605.08998). The construction here combines an integral version of that principle with a diagonal scaling. It works also when the requested rank does not divide the matrix size. I have not established priority for the general result.

## 1. A sharp finite threshold

Take an $m\times N$ matrix $A$ with entries in $\{0,1\}$. Fix integers $1\le r<N$, $b\ge0$, $q\ge1$, and put $d=N-r$. A decomposition at these precisions is

$$
 A=Z+G+E,\qquad 2^b Z\in\mathbb Z^{m\times N},\quad
 G\in 2^q\mathbb Z^{m\times N},\quad
 \operatorname{rank}_{\mathbb Q} Z\le r.
$$

The entries of $G$ can be arbitrarily large. The real error is $E$. Write $\|E\|_{\max}=\max_{i,j}|E_{ij}|$ and set $\delta_N=1/(4N\cdot N!)$.

**Theorem 1.**

1. If $qd>br$ and $\|E\|_{\max}\le\delta_N$, then $A$ has column rank less than $N$ over $\mathbb F_2$. For a larger matrix it suffices to impose the error bound on the rows being tested.
2. If $qd\le br$ and $b\ge d$, there is a decomposition of **every** such $A$ with

   $$
   \|E\|_{\max}\le \frac{1}{2^{\lfloor b/d\rfloor}-1}.
   $$

Thus, at fixed $N,r$ and $b\to\infty$, the exact last precision at which a universal rank-$r$ construction with vanishing error is possible is $\lfloor br/(N-r)\rfloor$. A single further bit defeats it already for $A=I_N$. Here universal means it works for every binary target. The construction is allowed to know the target.

### Lower bound

Select any $N$ rows. By multilinearity in the rows, a term of $\det(Z+G)$ with $j$ rows from $Z$ vanishes if $j>r$. Otherwise it belongs to

$$
 2^{q(N-j)-bj}\mathbb Z\ \subseteq\ 2\mathbb Z.
$$

For an $N\times N$ matrix with entries of magnitude at most one, expanding the products in the determinant gives

$$
 \left|\det(A-E)-\det A\right|
 \le N!\big((1+\delta_N)^N-1\big)<1 .
$$

Indeed $N\delta_N\le 1/4$ and $e^u-1\le2u$ there. Both determinants are integers, so they coincide. Every size-$N$ minor of $A$ is even. This is the desired deficiency. In particular the lower bound requires no conditioning assumption on real singular values.

### A cyclic integral frame

We first construct integer columns $v_0,\ldots,v_{N-1}$ in $\mathbb Z^r$ with the following properties.

* Every cyclic interval of $r$ columns has determinant $\pm1$.
* Every $r$-column determinant belongs to $\{-1,0,1\}$.

For $N=r$ take the identity. If $N\ge2r$, start with the pair $(N-r,r)$ and duplicate the initial block of $r$ columns immediately next to itself. A consecutive window crossing the repeated block boundary is a cyclic rotation of the initial block. The other windows are inherited. Repeated columns give zero in arbitrary minors, and all others are inherited up to ordering.

For $r<N<2r$ first construct a matrix of size $d\times N$ for $(N,d)$, where $d<r$. Its first $d$ columns are unimodular. Multiplication on the left by their inverse gives $[I_d\mid B]$ over the integers. Use $[-B^\mathsf T\mid I_r]$ for the desired frame. An $r$-column determinant here is, up to sign, the complementary $d$-column determinant of the first matrix. Expanding both determinants on the selected identity columns gives the same minor of $B$ up to transpose and sign. A cyclic interval has cyclic-interval complement. These two recursions terminate by decreasing $N+r$.

Let $w_i$ be the integral linear functional taking value 1 on $v_i$ and vanishing on the preceding $r-1$ columns in cyclic order. The first property gives existence over $\mathbb Z$. Cramer’s rule with the second property gives

$$
 R_{ij}=w_i(v_j)\in\{-1,0,1\},\qquad
 R_{ii}=1,\qquad
 R_{ij}=0\quad\text{unless }j\in\{i,\ldots,i+d\}\pmod N .
$$

The matrix $R$ has rank at most $r$ by factorization, and rank at least $r$ by its first $r$ rows and columns, which form a unit upper triangular matrix.

### Upper bound

Let $e_i=\lfloor ib/d\rfloor$ in the ordinary order $0\le i<N$, let $D=\operatorname{diag}(2^{e_i})$, and put $M=DRD^{-1}$. Split $M=I+U+L$ into the identity and the strictly upper and lower parts. Put $s=\lfloor b/d\rfloor\ge1$.

* Above the diagonal a nonzero requires $1\le j-i\le d$. Thus $(j-i)s\le e_j-e_i\le b$. In particular $2^b U$ is integral. Every absolute row sum and column sum of $U$ is at most $\sum_{h\ge1}2^{-hs}=1/(2^s-1)$.
* Below the diagonal a nonzero requires $i-j\ge N-d=r$. Therefore $e_i-e_j\ge\lfloor rb/d\rfloor\ge q$. Every entry of $L$ belongs to $2^q\mathbb Z$.

Use

$$
 Z=AM,\qquad G=-AL,\qquad E=-AU .
$$

The maximum entry error follows from the column bound. All other requirements follow from the construction. The proof also works in base $a\ge2$ replacing 2 by $a$ throughout, with the lower bound taken modulo any prime factor of $a$.

## 2. What a single cut of the ATG bound can detect

Here the norm changes to relative Frobenius error. For $A=I_N$, let $\rho_N(b,q,\epsilon)$ be the minimum possible $\operatorname{rank}(Z)/N$ at the same grids and $\|E\|_F\le\epsilon\sqrt N$. Allow any rank, including $N$.

**Theorem 2.** On any sequence $N\to\infty$, $b\to\infty$, $q\ge1$, for fixed $0<\epsilon<1$,

$$
 \rho_N(b,q,\epsilon)
 =(1-\epsilon^2)\frac{q}{q+b}+o(1) .
$$

There also exist decompositions with $\|E\|_F/\sqrt N\to0$ and rank fraction at most $q/(q+b)+o(1)$. This vanishing-error assertion chooses its own error rate. At exactly zero error full rank is forced.

**Proof.** The lower bound is the one-cut theorem cited above,

$$
 \rho_N\ge (1-\epsilon^2)\,
 \frac{q-\log_2(1+\epsilon/\sqrt{1-\epsilon^2})}{q+b}.
$$

For the upper bound choose $h=\lfloor\sqrt b\rfloor$ and $\eta=(2^{\lfloor b/h\rfloor}-1)^{-1}$. Partition a retained identity block of size $M$ into pieces of size $h$ and at most one smaller piece. For a piece of size $m$ take $r=\lceil mq/(q+b)\rceil$. Use the identity if $r=m$ and Theorem 1 otherwise. Each row has Euclidean error at most its absolute row sum, bounded by $\eta$. The total rank is at most $Mq/(q+b)+M/h+1$.

For vanishing error use $M=N$. For fixed positive error and large $b$ take

$$
 M=\left\lceil N\frac{1-\epsilon^2}{1-\eta^2}\right\rceil\le N .
$$

On the omitted coordinates set $Z=G=0$, $E=I$. Then $\|E\|_F^2\le N-M+M\eta^2\le N\epsilon^2$. This proves the formula. If instead $b$ stays bounded and $\epsilon\to0$, any nonzero real error entry has magnitude at least $2^{-b}$. Only $o(N)$ rows can have such an error. The other rows of $Z$ equal identity rows modulo 2, hence the rank fraction tends to 1.

For a product of shared indices at **one fixed cut**, the nonzero portion of the flattening consists of repeated $I_N$ blocks in a rectangular array. Repeat the constructed approximation in every block and set the discarded zero entries to zero. The rank and relative Frobenius error are unchanged. This does not produce a single low-cost tensor network working at all cuts. In particular it does not address the planar wire bound of ATG Theorem 1.1.

## 3. Verification and use

[Exact Python construction](checks/mixed_rank.py) · [Recorded matrices and rational checks](evidence/mixed_rank.json) · [Collatz detector](affine-detector.md) · [Structured handoff](handoffs/mixed-rank.json)

From the repository root, run

```
python rigidity/checks/mixed_rank.py --check
python rigidity/checks/mixed_rank.py --one 5 2 48
```

The default suite checks 132 parameter choices and 2,008 maximal frame minors. For $(N,r,b)=(5,2,48)$, the precision $q=32$ is attainable with column error at most $4295032833/281474976710656<1/2400$. At $q=33$ the determinant argument rules out every rank-two approximation of the identity with maximum error at most $1/2400$. The experiment tests the formulas and precision bookkeeping. The two theorems above use symbolic arguments.
