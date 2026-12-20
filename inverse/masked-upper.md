# Charging only the observed starts

**Status.** A finite construction with explicit error, using the adaptive transfer with a sparse initial mask. It meets the upper target on the five checked windows. The checked starting list is finite. An argument for unbounded windows is open.

## 1. Insert the Hankel multiplicities before transferring

The unmasked [upper bound](adaptive-upper.md#3-explicit-finite-hankel-upper-bounds) uses the estimate $NY^{3/2}$ on an entire sum. This can be very loose. At $X=512$, $N=16$, $L=1536$, $n=2$, $\theta=1/2$, the rounded upper bounds on squared error in the [exact replay](certificate.json) are 128441 for the cycle bit and 210635 for the exit bit. There are only 8192 entries. The actual squared errors are 0 and 4978. This motivates changing the input to the same trit recursion.

Set $s=3/2$. For an odd $x$ let $w_H(x)$ count pairs $(m,j)$ in the Hankel array with $\operatorname{oddpart}(m+j)=x$. The [halving argument](hankel-upper.md#2-a-common-estimate-for-real-errors) gives $w_H(x)\le N$. Put $Y=2X+N$, choose $3^M>Y$ and let the initial function on trit residues be

$$
 G(r)=
 \begin{cases}
  w_H(r)\lceil r^s\rceil & 21<r<Y,\ r\ {\rm odd},\\
  0 &\text{otherwise},
 \end{cases}
 \qquad 1\le r\le3^M.
$$

Use [recursion (2)](adaptive-upper.md#1-adaptive-arithmetic-multiplier) with $V_{0,M}=G$. Write $V_{n,M}[G]$ for the output. It inherits both local valuations because $G$ is integral. Its trit mean is at most the contraction factor in (4) there times the initial mean.

Take $Z$ all ones, $G_{\rm divisible}=0$, $b=0$ and arbitrary $q\ge4\log_2 N+4$. Define

$$
 W_{n,M}(L)=\sum_{\substack{21<y\le L\\y\ \rm odd}}
         V_{n,M}[G](y)y^{-s}.
$$

For $c_L$, the squared Frobenius error is at most $W_{n,M}(L)$. For $b_L$ add $\sum_{x+1>(2/3)^n(L+1)}w_H(x)$. Indeed every bad odd start has kept the bad bit above 21 through depth $n$ unless it has already exited. Its contribution to the expansion of $W$ is at least $G(x)x^{-s}\ge w_H(x)$. The growth inequality bounds early exits. Thus the real upper now charges precisely the sources carried by the matrix, with a controlled periodic extension.

## 2. Direct certificate without materializing a giant trit ring

The contribution from sources beyond the initial period is at most

$$
 \epsilon_{\rm alias} =
 \frac{2\|G\|_\infty(91/89)^n}{\sqrt{3^M-1}} .
 \tag{1}
$$

This follows by summing $x^{-3/2}$ by integral comparison and using $w(x)\le1$ in the path formula. Inside the first period the expression is the finite sum

$$
 \sum_{\substack{x\in\operatorname{supp}G\\21<S^n x\le L}}
    G(x)x^{-s}\prod_{i<n}w(S^ix)^s c_M(S^ix).
 \tag{2}
$$

At the five tested dyadic windows the checker follows the observed odd starts until 1 and records the maximum odd stopping time $n$. Thus (2) is zero. With $M=n+1$, $L=3X$ for the cycle test and $L=2^n$ for the exit test, (1) is below one and there is no early exit at the latter cap. The squared residual is a nonnegative integer, so it vanishes. In particular the requested rank, precision and norm bounds hold on these windows.

| $X$ | $N$ | Odd starts in the mask | $n$ | Upper bound on (1) |
|---:|---:|---:|---:|---:|
| 512 | 16 | 508 | 65 | $8.0\cdot10^{-10}$ |
| 1024 | 32 | 1028 | 66 | $2.7\cdot10^{-9}$ |
| 2048 | 64 | 2068 | 87 | $2.4\cdot10^{-13}$ |
| 4096 | 128 | 4148 | 96 | $1.2\cdot10^{-14}$ |
| 8192 | 256 | 8308 | 101 | $4.8\cdot10^{-15}$ |

Run the following command from the repository root.

~~~text
python inverse/check.py --check
~~~

## 3. Boundary of the result

The same first-period trajectories alone would verify the finite conclusion. The calculation checks the arithmetic upper mechanism and its normalization. It provides no extrapolation from those stopping times. For unbounded windows the missing estimate is an upper bound on (2), plus the early-exit term where applicable, leaving room for (1) below $N^{2/3}/4$. The observation that the sparse initial mean tends to zero when $M$ grows is insufficient, because the actual initial weights remain fixed.
