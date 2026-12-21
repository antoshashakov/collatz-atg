# A finite annulus for widened negative lifts

**Paper upper, boundedness only.** This changes the arithmetic input in [the single-progression construction](negative-lifts.md). Instead of one point per modulus, allow an interval with width equal to the index of the point. Beyond an explicit scale use the stationary trit approximation. Both outside portions of the signed sum can then be removed. In particular the upper end below is $O(D\,6^D)$ with no implicit exponent from a mixing theorem.

[Reproduction](checks/negative_lifts.py) · [Data](evidence/negative_lifts.json) · [Handoff](handoffs/lift-annulus.json)

## 1. Construction

Take $D\ge8$, $q=2^D$, $1\le H\le D$, $Z=Hq^2$ and
$$
  Y=\left\lceil (Z+1)(3/2)^D\right\rceil,\qquad
  k=12D,\qquad X=2^k,\qquad L\ge3X,\qquad \ell=\lfloor D/8\rfloor .
$$
Use the [actual weights and normalized late fraction](negative-lifts.md#1-finite-test), and the transfers $B$ and $A$ from [the progression argument](odd-ap.md#1-the-estimate). Write $\rho_s=A^s1$ and $M_D=D(D+1)/2$. On the positive integers put
$$
 \begin{aligned}
 u(x)&=\sum_{m\ge1}\frac qm\,\mathbf1_{\{1\le mq-x\le m\}},\\
 g(x)&=\begin{cases}u(x)&x\le Z,\\ \rho_\ell(x)&x>Z,\end{cases}\\
 h(y)&=\frac1{M_D}\sum_{j=1}^D (B^j g-g)(y).
 \end{aligned}
$$
Overlaps in $u$ are counted with their multiplicities. Each summation is finite, with $x/q<m\le x/(q-1)$. Neither $u$ nor $g$ is assumed periodic.

We obtain
$$
 \boxed{\quad
    \Lambda_{k,L}\le C \sum_{Hq\le y<Y} h(y)\frac{W_L(y)}y
                       +O(H/D).
 \quad} \tag{1}
$$
The upper constant $C$ is positive and absolute. For instance use $H=\lfloor\sqrt D\rfloor$ and $L=3X$. If the signed annular sum has nonpositive liminf then the [late-exit test](../research/late.md) gives boundedness. The same implication uses the integral approximation of rank $\le X/(32\cdot16)$ at zero denominator and divisible-error cost, with its additional vanishing prefix loss in squared norm divided by $X(X/32)$. We have not proved the needed signed cancellation.

## 2. Both discarded regions

For $y<Hq$, every contributing predecessor $x$ at any of the first $D$ dates has $x\le2^D y<Z$. Thus only the widened input occurs. Write $x=mq-b,\ 1\le b\le m$. The first $D$ bits agree with those of $-b$. With $b_i=-T^i(-b)$ and the negative product $V_i$ of [the lift identity](negative-lifts.md#2-the-negative-arithmetic),
$$
  T^j x=3^{p_j}2^{D-j}m-b_j,\qquad
  3^{p_j}2^{-j}=b_jV_j/b,\qquad
  T^j x\ge x b_jV_j/b .
$$
In particular $T^j x<Hq$ implies $b_j V_j\le 2H$, which can occur at most $12H$ times by the telescoping reciprocal bound. The harmonic weight at the endpoint before $W_L$ is at most $q/(mx)\le2/m^2$. Since $m\le2Hq$, summation over the $m$ possible $b$ gives
$$
            \sum_{y<Hq}\frac{h(y)_+}{y}
        \ll \frac H{D^2}\sum_{m\le2Hq}\frac1m
        \ll H/D .                                            \tag{2}
$$

For $y\ge Y$ every predecessor at these dates exceeds $Z$ because $T^j x+1\le(3/2)^j(x+1)$. Write $h_0$ for the expression defining $h$ with $g=\rho_\ell$ everywhere. Thus $h=h_0$ above this cutoff. The stationary law $\rho$ satisfies $B\rho=\rho$ and $\|\rho_\ell-\rho\|_1\ll_A D^{-A}$ by the [trit argument](odd-ap.md#3-changing-the-trit-depth-at-finite-cap). Haar $L^1$ contraction therefore gives
$$
        \|B^j\rho_\ell-\rho_\ell\|_1\le2\|\rho_\ell-\rho\|_1,
        \qquad \|h_0\|_1\ll_A D^{-A-1}.
$$
The period $3^{\ell+D}$ is smaller than $Y$. Each octave from $Y$ onward therefore pays $O(\|h_0\|_1)$ against the absolute harmonic weights by complete periods and one extra period. Through $X^{1/2}$ there are only $O(D)$ octaves. This proves
$$
          \sum_{Y\le y\le X^{1/2}}\frac{|h(y)|}y
            \ll_A D^{-A}.                                   \tag{3}
$$

## 3. Comparing to the actual late count

Use $\mu=\mathcal H(1)$ from [the finite label comparison](negative-lifts.md#3-upper-with-the-actual-finite-labels). We have $\Lambda_{k,L}\le C_0\mu+O(1/D)$ there. We now show directly
$$
      \sum_{y<Y} h(y)W_L(y)/y=c\mu+O(1/D),
      \qquad c=\ln 2-\tfrac12\ln 3 .                         \tag{4}
$$
The endpoint errors require a little care because $D$ is a fixed fraction of $k$.

For any $f$ of period $3^a$ with $0\le a\le \ell+D$, let
$$
 J_f=\sum_{y>0} R(y)(Bf-f)(y)W_L(y)/y,
$$
with $R$ the [linear cutoff in the logarithm](negative-lifts.md#1-finite-test). A **single** step of the same boundary identity (8)–(9) gives
$$
  J_f=\ln 2\,\mathcal H(f)-\tfrac12\ln3\,\mathcal O(f)
                  +O(\langle|f|\rangle/k) .                   \tag{5}
$$
Indeed the end intervals now have bounded logarithmic length and start above a constant times $X^{1/4}=2^{3D}\gg3^a$. They cost $O(\langle|f|\rangle)$ in unnormalized harmonic weight. At the moving boundary both steps are internal. This also proves $\mathcal H(|f|)+\mathcal O(|f|)\ll\langle|f|\rangle$.

Each $B^r\rho_\ell$ for $0\le r<D$ has mean one and differs from $\rho_{\lfloor\sqrt D\rfloor}$ by $O_A(D^{-A})$ in mean absolute norm by the same stationarity argument as in §2. The [finite trit comparison](../atg/finite-flux.md#2-uniform-comparison-within-the-cap) applies to the latter row minus one in $\mathcal O$, giving error $O_A(D^{-A})$. In $\mathcal H$ write $x=2^v z$, $z$ odd. Up through $v\le k/16$ use the same comparison on the shifted interval with the row at $2^v z$, which keeps its trit mean and period. Larger $v$ have exponentially small cost by the supremum bound $3^{\lfloor\sqrt D\rfloor}$ and the count of multiples of $2^{\lfloor k/16\rfloor}$. Thus the means in (5) can be replaced by $\mu$ with error $O(1/k)$, using $\mathcal O(1)=\mu+O(1/k)$ as well. Consequently
$$
 \sum_{y>0} R(y)h_0(y)W_L(y)/y
     =\frac1{M_D}\sum_{j=1}^D\sum_{r=0}^{j-1} J_{B^r\rho_\ell}
     =c\mu+O(1/k).
$$

Now $g-\rho_\ell$ is supported on $x\le Z$ and every forward image through $D$ lies below $Y<X^{1/4}$ for large $D$. All these images have $R=1$ and every intermediate step is internal. The exact product identity for $W_L$ therefore gives
$$
         \sum_{y>0} R(y)(h-h_0)(y)W_L(y)/y=0.                  \tag{6}
$$
Discard the part above $Y$ by (3). This proves (4), and (2) gives (1).

## 4. What the change of input buys

The identity (6) matters when trying to improve the upper. Altering only the input on $x\le Z$ cannot change the signed total before removing an interval. The new input gives (2) for the positive part while retaining negative contributions from $x$ below $Z$. A zero input there would also make (2) true by the crude halving bound, but would leave no negative terms there for a pointwise comparison. For this test even the same-type inputs with $0\le u'(x)\le u(x)$ on $x\le Z$ have the bound (2). One may choose these coefficients after identifying the actual images. To prove a vanishing cost by an unsigned relaxation, the positive part must be taken **after** combining terms.

All trajectories used to form the coefficients on the annulus are finite. A direct forward enumeration can start with all $x\le qY$, since no larger input reaches below $Y$ within $D$ dates. Accumulation takes $O(D qY)$ word operations before accounting for rational precision and row preparation. The true weight $W_L$ is a separate finite first-exit or repetition test. None of these finite descriptions is a uniform asymptotic estimate.

## 5. Verification

The [script](checks/negative_lifts.py) verifies the widening identities and (6) at smaller parameters using the nonconstant row $\rho_1$ for the replacement and the cap $L=Y$ for this finite check. In particular $D=4,H=2$ has $Z=512$, $Y=2598$. There are 691 changed coefficients before dividing by $M_D$. Both signs have nonzero weighted mass and those masses agree exactly as rational numbers. The proof uses (6) only when all images through $D$ lie below the cutoff, which is checked explicitly in these examples. These finite checks do not use the asymptotic progression comparison.
