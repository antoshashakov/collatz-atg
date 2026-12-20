# A two-error bound for cyclic addition

[Application to isolated outcomes](isolation.md) · [Integer replay](../checks/trace.py) · [Handoff](handoffs/cyclic-transfer.json)

**Paper deduction, conditional on ATG.** The target is a convolution table. It is a linear code with known exact cost by [ATG Appendix A, Theorem A.1](../preprints/arithmetic-tensor-geometry.pdf). That statement alone does not handle approximation. In the presence of a norm error **and** a large divisible error an arbitrary Fourier change of basis can lose the arithmetic hypothesis. One simultaneous trace on several copies restores dyadic coefficients. This is an adaptation of the trace principle in [§§1.3 and 16](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5560-L5640), not an invocation of the approximation theorems there.

## Finite statement

Work over the unit equilateral triangle. Put $\Delta=3/2$ and $N=2^n$ with $n\ge1$. The tensors are

$$
 C(i,j,k)=\mathbf1_{i+j+k=0\bmod N},\qquad
 D(i,j,k)=\mathbf1_{i=j=k}
$$

on indices $0,\ldots,N-1$. Write $\mathcal P$ for ATG's supremum of ordinary complex spectral values on the plane. Both exact tensors have value $\Delta n$. For $C$, this also follows by the invertible local Fourier maps below.

Suppose $C=Z+G+E$ with $2^b Z$ integral, $G\in 2^q\mathbb Z$ entrywise, $b\ge0$, $q\ge1$ integers and $\|E\|_F\le\epsilon N$. Pick any integer $t\ge1$ with

$$
 Q=q-(t-1)b-2nt\ge1,\qquad B=t(b+2n).
$$

Define $e=(1+\epsilon)^t-1$, $\alpha=\log_2(1+3e)$, $\beta=B/(q+b)$ and $\theta=1-\alpha-\beta$. If $\theta>0$, then

$$
 \boxed{\mathcal P(Z)\ \ge\ \Delta n-\frac{\Delta(n-1)}{t}
       -\frac{3n(\alpha+\beta)+(\Delta/t)\log_2 3}{\theta}.} \tag{1}
$$

Only [ATG Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L233-L303) and its spectral rules are needed. The next section states a stronger constant using Theorem 8.1. This is a lower bound on approximation cost. It supplies no upper bound on orbit growth.

## Proof

Let $\zeta=\exp(2\pi i/N)$. For odd $u$ modulo $N$ let $F_u(a,j)=\zeta^{uaj}$. Orthogonality gives $F_u^*F_u=NI$. With $L_u=N^{-2}F_u^{\otimes3}$ one has

$$
 L_u C =D,\qquad \|L_u\|_{\mathrm{op}}=N^{-1/2}.
$$

Indeed at output $(a,b',c)$ the free sum is over the two characters with frequencies $u(a-c)$ and $u(b'-c)$. Group all copies at the three original sites. Define the averaged operator

$$
 \mathcal T_t=\frac{1}{N/2}\sum_{u\ {\rm odd}}L_u^{\otimes t}.
$$

The **same** $u$ is used on all $t$ copies. This costs $N/2$ summands in total. For each matrix entry the phase is a single character with exponent $u s$, where $s$ is the sum of the $3t$ input-output products. Its average equals

$$
 \frac2N\sum_{u\ {\rm odd}}\zeta^{us}=
 \begin{cases}
   1 & s=0\bmod N,\\
  -1 & s=N/2\bmod N,\\
   0 & \text{otherwise}.
 \end{cases}
$$

Consequently $\mathcal T_t$ has entries in $N^{-2t}\mathbb Z$, including the averaging factor. It sends $C^{\otimes t}$ to $D^{\otimes t}$.

First group $Z+G=C-E$. This ordering is essential because the norm of $G$ is unrestricted. Put

$$
 \begin{aligned}
 Z'&=\mathcal T_t Z^{\otimes t},\\
 G'&=\mathcal T_t((Z+G)^{\otimes t}-Z^{\otimes t}),\\
 E'&=\mathcal T_t(C^{\otimes t}-(C-E)^{\otimes t}).
 \end{aligned}
$$

Then $D^{\otimes t}=Z'+G'+E'$. We have $Z'\in2^{-B}\mathbb Z$. Any expansion term in $G'$ has at least one copy of $G$, so its entries are divisible by $2^Q$. No mixed term was estimated in real norm. Since $\|C\|_F=N$ and $\|D\|_F=\sqrt N$,

$$
 \|E'\|_F\le N^{-t/2} N^t((1+\epsilon)^t-1)=e\|D^{\otimes t}\|_F.
$$

For every ordinary planar functional the $N/2$ summands in $Z'$ are local images of $Z^{\otimes t}$. Its sum rule therefore gives $\mathcal P(Z')\le t\mathcal P(Z)+\Delta(n-1)$. Apply ATG Theorem 1.1 to $D^{\otimes t}$ using $B+Q=b+q$, the format size $N^{3t}$, and diameter 1, then divide by $t$. This gives (1). Replacing an actual error by its upper bound is legitimate since the loss in (1) increases with $\alpha+\beta$.

Using Theorems 5.8 and 8.1 instead gives the same inequality with $3n(\alpha+\beta)$ replaced by $(\sqrt{3}-\Delta)n(\alpha+\beta)$ by gathering at the centroid. We have still bounded the entropy of the three error fractions by $\log_2 3$.

## Consequences and boundaries

**High precision.** For any sequence $N=2^n\to\infty$ with $\epsilon=o(1)$ and $(b+n)/q=o(1)$,

$$
                       \mathcal P(Z)\ge (3/2-o(1))n.
$$

Choose $t\to\infty$ slowly enough that $t(\epsilon+(b+2n)/(q+b))\to0$. Then $Q\ge1$ eventually and $\alpha+\beta=o(1)$. Taking $t=1$ at the outset would lose almost the entire bound in the cost of the trace.

**Only a real error.** When $G=0$ and $Z$ is arbitrary complex, a single unitary Fourier change and [ATG Theorem 8.3](../preprints/arithmetic-tensor-geometry.pdf) give

$$
                \mathcal P(Z)\ge\Delta\log_2(N\gamma^2),
 \qquad \gamma=\frac{|\langle Z,C\rangle|}{\|Z\|_F\,N}>0.
$$

This allows a decaying correlation. The arithmetic trace is unnecessary here.

**Small modular precision with very accurate real data.** There is a distinct bound requiring only $q\ge1$, $b/q=o(1)$ and $\epsilon=o(N^{-1/2})$. Choose a set $A\subset[0,N/2)$ of $M=N^{1-o(1)}$ integers with no nonconstant three-term arithmetic progression. For completeness take $h=\lfloor\sqrt n\rfloor$, $s=2^{\lfloor(n-1)/h\rfloor-1}$ for large $n$, and $h$ digits from $[0,s)$ in base $2s$. A level of the sum of squared digits contains at least $s^h/(1+h(s-1)^2)$ vectors. There is no carry in $a+b=2c$ and equality of the three squared norms forces $a=b=c$. All codes are below $N/2$. This is the [Behrend construction](https://doi.org/10.1073/pnas.32.12.331).

Restrict the legs to $A,A,-2A$ modulo $N$ using the same ordering. The last list is injective and the restricted tensor is $D_M$. To control errors, translate the three lists by $u,v,-u-v$ for independent uniform $u,v$ modulo $N$. Each of the $M^3$ entries samples uniformly in its sum fiber of size $N^2$. In any one fiber there are at most $M^2$ test entries, since the last index is determined by the other two. Hence the expected squared error is at most $M^2\|E\|_F^2/N^2\le M^2\epsilon^2$. Relative to $\|D_M\|_F^2=M$ this is $o(1)$. Some restriction works. ATG Theorem 1.1 applies with the original $q,b$ and gives the same asymptotic lower bound. If the norm error is confined to the zero-sum fiber, its multiplicity is just $M$ and $\epsilon=o(1)$ suffices.

**Why the distinction matters.** A dyadic denominator can erase every matrix-cut test when allowed to grow too fast. Likewise a trace with $Q\le0$ gives no positive divisibility. The integer test in [checks/trace.py](../checks/trace.py) exhibits the sharp $2nt$ loss for this transform on a single coordinate. That is a limitation of the transform. No impossibility result for every low-precision transfer is claimed.

## What the extension buys

On an isolated signal the three input legs are individually uniform, and so is every pair on the normalized zero-sum support. Any two legs by themselves therefore lose the relation. All three together carry the geometric price above, even with a perturbation in two norms. The [application](isolation.md) specifies the unproved Collatz estimates. The lower bound remains true for a manufactured impulse. Excluding such an impulse must use actual dynamics.
