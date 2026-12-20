# One exceptional label and the cost of adding two offsets

[Local rank proof](hankel-windows.md) · [Integer replay](checks/hankel_tensor.py) · [Evidence](evidence/hankel_tensor.json) · [Handoff](handoffs/hankel-tensor.json)

**Paper deduction using ATG.** A single exceptional integer forces the full leading planar spectral cost for each of two unweighted tensors, even with simultaneous real and divisible errors. The proof also works for a finite cap as soon as both bit values have unit witnesses. The unresolved direction is to construct cheaper approximations from the arithmetic of the map.

## Statement

Use the unit equilateral triangle and write $\mathcal P$ for the supremum of complex planar spectral functionals in [ATG Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L233-L303). Take $d=2^n$, $n\ge3$, $X=64d$, $X\le t<2X$ and $0\le j,k<d$. Let $f$ be a bit satisfying the hypotheses of [Theorem 1](hankel-windows.md#1-the-local-lemma), including two values on integers prime to 3 in $[X+2d-1,2X)$. Either tensor may be used.

$$
 T(t,j,k)=f(t+j+k),\qquad
 T^\circ(t,j,k)=f(t+((j+k)\bmod d)).
$$

Write $Y$ for the chosen tensor, and assume along a sequence $n\to\infty$ that

$$
 Y=Z+G+E,\quad Z\in2^{-b}\mathbb Z,\quad G\in 2^q\mathbb Z,\quad
 \|E\|_F\le d/8,\quad (b+n)/q=o(1)
$$

entrywise for the lattice conditions, with integers $b\ge0,\ q\ge1$. Then

$$
 \boxed{\mathcal P(Z)\ge\tfrac32 n-O\!\left(\log n+
                     \frac{n(b+n)}{b+q}\right).}
$$

For $T^\circ$ one may replace $d/8$ by $c d$ for any fixed $0\le c<1$, with constants depending on $c$. When $E=0$ the leading bound $(3/2-o(1))n$ holds under just $b/q=o(1)$. The order $d$ is an **absolute** error scale. Dense bits have norm of order $d^{3/2}$.

## Exact extraction

Consider the first $p$ columns $A$ of $H_X(f)$, where $p=2d-1$ for the ordinary sum and $p=d$ for the wrapped sum. Let $W_{\ell,jk}$ indicate that the chosen sum of $j,k$ is $\ell$. Flatten on the first leg. Then $Y=AW$. The [all-fields rank theorem](hankel-windows.md) gives an integer left inverse of $A$ by Smith normal form. Apply it and sum the resulting rows by their index modulo $d$. The result is

$$
 C(i,j,k)=\mathbf1_{i=j+k\bmod d}.
$$

All changes so far are on one leg only. If $E=0$ they preserve both lattice conditions at the original precision. Negate the first index and apply the [small-precision restriction](../research/cyclic-transfer.md#consequences-and-boundaries), which restricts to a large three-term-progression-free set before invoking ATG. No bound on the size of an integer inverse is needed.

Without any errors $\mathcal P(Y)\ge\tfrac32 n$ by the complex Fourier change below. For the wrapped sum there is equality, as $Y$ is also a restriction of $C$. For the ordinary sum the upper bound is $\tfrac32\log_2(2d-1)$ by taking cyclic addition on $2d-1$ letters and restricting both summands. Thus the price is sharp to within an additive constant. A small real error can be magnified by the integer inverse. The next argument avoids using that inverse for real errors.

## Real and divisible errors together

### 1. Recover a subspace of offsets with bounded amplification

Let $M=WW^\top$. The diagonal entries of $M$ are $1,2,\ldots,d,\ldots,2,1$ or all $d$, respectively. Let $V=M^{-1/2}W$, so $VV^\top=I$. Write

$$
 U=Z+G=Y-E,\quad B=UV^\top=A\sqrt M-EV^\top,\quad
 E_\perp=E(I-V^\top V).
$$

Then $U=BV-E_\perp$. Keep all $s$ singular values of $B$ at least $\sqrt d/16$. We claim $s\ge p/(n+5)$.

The product of the singular values of $A\sqrt M$ is at least $\sqrt{\det M}$, since $\det(A^\top A)$ is a positive integer. This lower bound is at least $(\sqrt d/2)^p$. In the triangular case use $\det M=(d!)^2/d$ and $d!\ge(d/e)^d$. If $s<p/(n+5)$, take the right singular basis of $B$. Along the discarded directions the root mean square of the column norms of $A\sqrt M$ in this basis is at most

$$
 \sqrt d/16 + (d/8)/\sqrt{p-s}\le\sqrt d/4.
$$

Each remaining column norm is at most $\|A\sqrt M\|_F\le 8d^{3/2}$. Hadamard's inequality and the arithmetic-geometric mean bound on squared norms yield $2^{-p}\le(8d)^s4^{-(p-s)}$, contradicting the assumed $s$. In the wrapped case with error $cd$, take threshold $(1-c)\sqrt d/4$. If $s/d$ is sufficiently small depending on $c$, the same discarded root mean square bound is at most $(1+c)\sqrt d/2$. Since $\det M=d^p$, this gives $s\gg_c d/n$. Larger $s/d$ already suffices.

### 2. Use two choices of signs to preserve correlation

Let $P$ be the orthogonal projector onto the retained right singular directions and $B_s^\dagger$ the truncated pseudoinverse, so $B_s^\dagger B=P$. For $\sigma=\pm1$ set

$$
 F_\sigma(i,\ell)=\mathbf1_{i=\ell\bmod d}\sigma^{\lfloor\ell/d\rfloor},
 \qquad K_\sigma=F_\sigma\sqrt M,\quad C_\sigma=F_\sigma W.
$$

Both $K_\sigma K_\sigma^\top=dI$, and the mean of $K_\sigma^\top K_\sigma$ over the signs is $M$. For at least one sign,

$$
 a=\|K_\sigma P\|_F^2\ge\mathrm{tr}(MP)\ge s^2/4.
$$

The last inequality follows by filling the $s$ smallest diagonal entries first, since $0\le P_{\ell\ell}\le1$, $\mathrm{tr}(P)=s$, and the $r$-th smallest weight is at least $r/2$. A single positive fold can annihilate the retained subspace.

Choose that sign. Let $L=K_\sigma B_s^\dagger$. Then $\|L\|_{\rm op}\le16$, $LU=K_\sigma PV-LE_\perp$ and $C_\sigma=K_\sigma V$. Orthogonality gives

$$
 \langle LU,C_\sigma\rangle=a,\qquad
 \|LU\|_F^2\le a+4d^2\le5d^2,\qquad
 \lambda=a/d^2\ge 1/(4(n+5)^2).
$$

For the larger wrapped error replace 16 by $4/(1-c)$ and adjust the constants. Here and below maps may depend on the whole decomposition. They need only exist to establish a spectral lower bound.

### 3. Amplify the correlation by averaging local maps

Let $D(i,j,k)=\mathbf1_{i=j=k}$. For $\sigma=-1$ multiply by the local phase $\exp(\pi\mathrm i(i-j-k)/d)$ to undo the sign on $C_\sigma$. Then apply $\bar{\mathcal F}\otimes\mathcal F\otimes\mathcal F$ with $\mathcal F$ the normalized discrete Fourier matrix. The resulting product unitary $\mathcal U_\sigma$ sends $C_\sigma$ to $\sqrt d\,D$ by character orthogonality. Thus

$$
 R=\operatorname{Re}\big((\lambda\sqrt d)^{-1}\mathcal U_\sigma LU\big),
 \qquad \langle R,D\rangle=d,\qquad
 \|R\|_F\le 4\sqrt5(n+5)^2\sqrt d.
$$

Average over independent uniform sign vectors on the first two legs and their pointwise product on the third, followed by a uniform simultaneous permutation of the legs' **index sets**. These are local maps. The signs erase the off-diagonal entries in expectation and the permutation averages the diagonal entries. The expectation is exactly $D$. The mean squared deviation of an average of $m$ independent samples is at most $\|R\|_F^2/m$. Take the least power of two $m\ge(n+5)^6$. Some such average has relative error $O(1/n)$.

### 4. Round on the bounded sum

Round the real and imaginary parts of every entry of the three complex factors of $(\lambda\sqrt d)^{-1}\mathcal U_\sigma L$ to the nearest multiple of $2^{-4n}$, putting the scalar and $L$ on the first leg. The operator norm of each rounding error is $O(d^{-3})$ by the Frobenius bound. The unrounded factors have operator norms at most $O((n+5)^2)$, 1 and 1. Telescoping gives a change $O((n+5)^2 d^{-3})$ in the product operator. Apply the change to **$U=Z+G$** of norm at most $8d^{3/2}+d/8$. There is no separate real norm bound on $Z$ or $G$. Rounding contributes $o(\sqrt d/n)$ to the averaged error.

The real part of a three-factor complex map on real input splits into four signed real product maps. Including the signed permutations and averaging, let $\mathcal R$ denote the resulting real map. With $\ell=12n+\log_2 m$, put $Z'=\mathcal R Z$, $G'=\mathcal R G$. They lie respectively in $2^{-(b+\ell)}\mathbb Z$ and $2^{q-\ell}\mathbb Z$, and $\|D-Z'-G'\|_F/\sqrt d=O(1/n)$. The sum rule gives

$$
 \mathcal P(Z')\le\mathcal P(Z)+\tfrac32\log_2(4m).
$$

Use [ATG Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L233-L303) on $D$ with diameter 1, $d^3$ entries, $\alpha=O(1/n)$ and $\beta=(b+\ell)/(b+q)$. As $q-\ell\ge1$ eventually, this proves the displayed estimate. This argument uses the ordinary spectral sum rule and the shared-index estimate.

## Which theorem would settle the problem?

Use the [computable caps](hankel-windows.md#3-separate-computable-targets-for-the-two-official-steps). For arbitrarily large dyadic $X=64d$, exhibit a decomposition as above with $\mathcal P(Z)\le(3/2-\delta)n$ for a fixed $\delta>0$. One sufficient certificate is a sum of $2^{o(n)}$ local restrictions of products of unit-length wires costing at most $(3/2-\delta)n$ bits each. A bad cycle supplies both colours for $c_{3X}$ at every late scale, contradicting this upper bound. A divergent orbit does the same for $b_L$ at every cap $L\ge3X$. A bound for the true reaches-one bit handles both. No such construction is supplied here.

The same lower estimate holds for planted defects whose two labels and internal identities persist on late windows. The multiplier and local identities alone cannot supply the needed upper estimate. At small cap $L=3X$ the actual escape label passes the lower-bound test unconditionally. The [replay](checks/hankel_tensor.py) tests extraction on finite labels, the need for a second sign, averaging and the dyadic Fourier step. These finite checks do not certify an infinite arithmetic compression.
