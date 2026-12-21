# A signed comparison of two moving odd progressions

**A paper estimate for actual exit labels.** The [negative lifts](negative-lifts.md) remove the lowest part of a signed sum. At the upper edge of [the shorter interval](../atg/critical-cut.md) we can pair two *different* moving progressions. On a fraction tending to one their two positive paths meet, with an exact difference in the binary clocks and no difference in the odd clocks. This gives cancellation for arbitrary bounded multiples of the indicated signed differences. The incoming term of the boundedness test has not been entirely paired.

[Replay](checks/adjacent_lifts.py) · [Data](evidence/adjacent_lifts.json) · [Structured report](handoffs/adjacent-lifts.json)

## 1. Actual labels at the critical size

Write $T(2u)=u$, $T(2u+1)=3u+2$, $T_-(x)=-T(-x)$, $\gamma=\log_2 3$, $\nu=1-\gamma/2$. Let $m$ be uniform on the integers in $[2^n,2^{n+1})$. Take integers $D\ge n$ and $J\ge0$. Put
$$
 d_D=2^D-1,\qquad x_D(m)=m d_D-1,\qquad
 E=\sqrt n+|D-n/\nu|+J^2 .
$$
For $n$ large, except on a set of probability $O((E/n)^{1/4})$, there is a $K$ with $1\le K\le n$ such that
$$
 \begin{aligned}
  T^{D+K} x_D(m)&=T^{D+J+K} x_{D+J}(m),\\
  p_{D+K}(x_D(m))&=p_{D+J+K}(x_{D+J}(m)),                    \tag{1}
 \end{aligned}
$$
where $p_t$ counts the odd departures in the first $t$ steps. The same $K$ works on the whole good set. This uses the [counted coalescence bound of Leen, Theorem 2.11](https://doi.org/10.5281/zenodo.23268751), as [stated in the construction](../research/anchors.md#what-is-known-about-pairs), and the [two-clock estimate (2)](../research/arrival-kernel.md#1-two-clocks). In particular the bound holds with no hypothesis about the eventual behavior of the negative orbits.

The error tends to zero if $D=n/\nu+o(n)$ and $J=o(\sqrt n)$. For $D=n/\nu+O(\sqrt n)$ and fixed $J$ it is $O(n^{-1/8})$. The inputs then have respective sizes $2^{(1+\nu)D+O(\sqrt D)}$ and $2^{(1+\nu)D+J+O(\sqrt D)}$. For fixed $J>0$ the two multipliers are odd and their gcd is $2^{\gcd(D,J)}-1$. One cannot apply the [independence statement for distinct fixed factors](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-19748c9459) uniformly over these growing factors.

Use the [first-exit weight](../atg/finite-flux.md#1-statement) $W_L$. For example take
$$
 L\ \ge\ 2^{n+1}2^{D+J}(3/2)^{D+J+n}.
$$
Then (1) identifies the two exit vertices when there is an exit. The second exit clock exceeds the first by exactly $J$, with equal total odd counts. Either both paths stay inside or both exit. The precise weight identity on good pairs is
$$
 \frac{2^D W_L(x_D)}{x_D}
       =\frac{2^{D+J} W_L(x_{D+J})}{x_{D+J}}.                    \tag{2}
$$
Indeed $T^t x+1\le(3/2)^t(x+1)$ keeps the two prefixes internal. Along such a prefix $W_L(x)/x=3^{p_t(x)}2^{-t} W_L(T^t x)/T^t x$. In particular,
$$
 \boxed{\quad
 \sum_{2^n\le m<2^{n+1}}
   \left|\frac{2^{D+J} W_L(x_{D+J})}{x_{D+J}}
          -\frac{2^D W_L(x_D)}{x_D}\right|
       \ll (E/n)^{1/4}.
 \quad}                                                        \tag{3}
$$
The two summands individually are at most $2/m$. Replacing $2^D$ and $2^{D+J}$ by $d_D,d_{D+J}$ costs $O(2^{-D})$. The same is true if both are replaced in the respective fractions by $x_D/m,x_{D+J}/m$.

## 2. Merging despite a variable power of three

Let $F_s(c)$ be the fraction of residues modulo $2^s$ where the two shortcut paths with shift $c$ fail to be equal at date $s$ with equal odd counts. Balanced equality depends only on the residue since the two affine slopes then agree. We use
$$
 F_s(c)\ll\sqrt{(1+\log(2+|c|))/s},\qquad F_s(0)=0.               \tag{4}
$$
For the negative rule the fraction is $F_s(-c)$ by reflection. The [independent estimate of Petojević and Tamura, Proposition 12.13 and Corollary 12.15](https://arxiv.org/pdf/2611.39424#page=49) has a logarithm in place of the square root of the logarithm. The stronger dependence in (4) matters when the displacement here can have order $\sqrt n$ **bits**. Both are preprint inputs.

Put $b_0=m+1$, $b_i=T_-^i b_0$ and $a_i=p_i^-(b_0)$, using the negative odd count. The [exact lift](negative-lifts.md#2-the-negative-arithmetic) gives
$$
 T^D x_D=z-b_D,\qquad T^{D+J}x_{D+J}=3^s z-b_{D+J},\qquad
 z=m3^{a_D},\qquad s=a_{D+J}-a_D\in[0,J].                      \tag{5}
$$
The power in $z$ depends on $m$. We cannot treat $z$ as uniformly distributed at binary precision merely because $3$ is odd.

Let $1\le K\le n$ and let $R$ record the entire negative path and cumulative counts from date $n$ onwards, including $b_n,a_n$. The joint law of $(R,m\bmod 2^K)$ differs in total variation by at most $O(\sqrt{K/n})$ from that of $(R,U)$ with $U$ uniform modulo $2^K$ and independent. To see this, independently shift $m$ by $h$ uniform on $[0,2^K)$, retaining the original $R$. This gives exactly the product law. The chance that $R$ changes when computed at $m+h$ is at most the average of $F_n(-h)$ by the complete period of $m$. Replacing the shifted interval by the original one costs at most $2^{K-n}\ll\sqrt{K/n}$. This proves the claim. In particular $z\bmod 2^K$ may now be replaced by an independent uniform at the same cost, by multiplication by the odd number $3^{a_D}$ **after** recording $R$.

For any fixed $R$, first remove the two additive shifts in (5). This costs at most $F_K(-b_D)+F_K(-b_{D+J})$ under that uniform law. Compare each $u=3^i z$ to $3u$ for $0\le i<s$. The balanced comparison of $2u,2u+1$ at date $K$ fails with probability at most $2F_K(1)$, the factor 2 accounting for even first inputs. After their first steps the inputs are $u$ and $3u+2$. On success they meet in $K-1$ more steps with the count for $u$ exceeding that for $3u+2$ by one. Advance both one more step. Finally $3u+2$ and $3u$ have a balanced comparison in $K$ steps at cost $F_K(2)$. These tests depend only on $z\bmod 2^K$. Transitivity gives exactly the count difference $s$ needed to cancel the prefix difference in (5).

Since $b_{D+J}\le(3/2)^J b_D$, (4), averaging and the square-root inequality give the following more general bound on the failure probability in (1) at the chosen $K$,
$$
   \ll\sqrt{K/n}
        +\sqrt{\frac{1+J^2+\mathbb E\log(1+b_D)}{K}} .          \tag{6}
$$
This remains true for finite $D\ge n,J\ge0$ chosen measurably from $R$, with $\mathbb E J^2$ in place of $J^2$. One can restrict the failure event to any event determined by $R$ and use the restricted expectation of the logarithm and $J^2$. For (2) the cap must then cover each selected pair.

## 3. Why the negative state is small enough

For all $D\ge n$,
$$
             \mathbb E\log(1+b_D)
                \ll \sqrt n + |D-n/\nu|.                        \tag{7}
$$
This conclusion concerns a single moving clock. It requires no assumption that a negative trajectory stays near its minimum afterwards.

Use the last maximum construction in [the negative calculation, §4](negative-lifts.md#4-a-larger-removed-interval), for any fixed $\gamma<\kappa<2$. Strip $v$ initial twos, then take the last maximum of the cumulative shortcut clock minus $\kappa$ times the gap count, on the odd trajectory. It exists since the clock after $r$ gaps is at most $\gamma r+\log_2 b_0$. At the maximum write $r$ for the gap count, $s$ for the clock since stripping, $a$ for the odd vertex and $t=v+s$. The reversed gaps satisfy $P_i\ge\kappa i$, and
$$
  b_0=2^v(a+V_r)\,2^s3^{-r},\qquad
  0\le V_r\le C_\kappa,\qquad V_r\equiv-a\bmod 3^r.              \tag{8}
$$
Here $P_i,V_r$ are as in [the two-clock estimate](../research/arrival-kernel.md#1-two-clocks). The subsequent negative prefixes have clock less than $\kappa$ times their odd count. For a partial gap extend to its end. Thus in $[2^h,2^{h+1})$ there are $O(2^{\sigma h})$ possible $a$, with $\sigma=H_2(1/\kappa)<1$, by the parity bijection for $T_-$ and the binomial tail on the first $h$ bits. In particular $\sum_a(1+\log a)/a<\infty$ over all possible vertices.

Fix $a,v$ and put $u=n-v-\log_2 a$. A word determines at most one $m$, and (8) gives
$$
   |s-\gamma r-u|\ll_\kappa1,\qquad
   2^{-n}\ll 2^{-v}3^r2^{-s}/a .
$$
Also $u$ is bounded below by a constant since $s\ge\kappa r$. Consequently
$$
 \mathbb E\left[\mathbf1_{\{a,v\}}
   \left(1+\frac{|s-u/\nu|}{\sqrt{1+u_+}}\right)\right]
       \ll_\kappa 2^{-v}/a .                                    \tag{9}
$$
Indeed sum [the kernel estimate (2)](../research/arrival-kernel.md#1-two-clocks) at the residue $-a$ as in [its summation (6)](../research/arrival-kernel.md#5-precisely-the-summations-needed). For each $r$ one may use any positive odd representative modulo $3^r$, since the bound is uniform. There are only boundedly many $s$ per $r$. For $r\asymp u\gg1$ the bound decays to any polynomial order in $|r-u/(2-\gamma)|/\sqrt u$, with prefactor $O(u^{-1/2})$. The extra weight in (9) costs one order. Outside a sufficiently broad comparable range use exponent $B>8$ since $|s-2r|$ is then comparable to $u+r$ for $u+r$ large. This also handles bounded $u$.

Summing (9) and using the summability in $a,v$ gives
$$
   \mathbb E |t-n/\nu|\ll \sqrt n,\qquad \mathbb E\log(1+a)\ll1 .
$$
Consecutive negative values have ratio between $1/2$ and $3/2$. Therefore $\log_2(1+b_D)\le \log_2(1+a)+|t-D|$, proving (7). Substituting in (6) and taking $K=\lceil\sqrt{nE}\rceil$ for $E<n$ proves (1). When $E\ge n$ the estimate is trivial.

There is an adaptive improvement. Choose $D$ as the **first date of the smallest** $b_i$ over $n\le i\le \lceil 2n/\nu\rceil$. This finite rule is determined by $R$. In (9), with exponent $B>14$, the weight may be replaced by $1+|s-u/\nu|^2/(1+u_+)$, giving $\mathbb E|t-n/\nu|^2\ll n$ by the same summability with $(1+\log a)^2$. Thus the split lies in the specified interval except with probability $O(1/n)$. Inside, $b_D\le a$. Outside, $\log(1+b_D)\ll n$ by the elementary growth bound. Hence $\mathbb E\log(1+b_D)\ll 1$. Formula (6) now gives $O(((1+J^2)/n)^{1/4})$ failure for a fixed increment, or the corresponding bound with $\mathbb E J^2$. All actual prefixes fit under $L=2^{20n}$ for $J=o(\sqrt n)$ and sufficiently large $n$.

## 4. A cancellation in the actual boundedness test

Use [the fixed-cutoff profile (2), (5)](../atg/critical-cut.md) with its large parameter denoted here by $d$, $H=1$, $k=12d$, $L\ge3\cdot 2^k$. Let $Q(y)$ be $\rho_{\lfloor d/32\rfloor}(y)$ times $P_{\rm fixed}(\log_2 y-d)$ there, supported on $[2^d,2^{(1+\nu)d}]$. For integers $d\le v\le\lfloor(1+\nu)d\rfloor$ set
$$
 D_v=\left\lfloor\frac{v}{1+\nu}\right\rfloor,\qquad n_v=v-D_v.
$$
These satisfy $D_v=n_v/\nu+O(1)$ and $n_v\asymp d$. For freely chosen real coefficients $|\omega_{v,m}|\le1$ define the signed function
$$
 P(y)=\frac1d\sum_v\ \sum_{2^{n_v}\le m<2^{n_v+1}}
    \omega_{v,m}\left(
       2^{D_v}\mathbf1_{y=x_{D_v}(m)}
       -2^{D_v+1}\mathbf1_{y=x_{D_v+1}(m)}\right).
$$
The pairs may straddle either boundary, so the sum below is over **all** positive $y$. Every selected pair fits the cap in §1. By (3), uniformly even for choices made after seeing the labels,
$$
 \Lambda_{k,L}\le C\sum_{y\ge1}
      [Q(y)-P(y)]\,W_L(y)/y+O(d^{-1/8}).                        \tag{10}
$$
Here $\Lambda_{k,L}$ is the probability that the first cap exit of a matrix cell is finite and later than $k$. The [late criterion](../research/late.md) now gives a precise remaining sufficient estimate. It would suffice to make the liminf of the signed sum in (10) nonpositive for a sequence $d\to\infty$. The squared remaining norm divided by the number of cells would then tend to zero on a subsequence, with rank at most $N/16$ for $N=2^k/32$ and no denominators or divisibility loss. This would give `noDivergentOrbit`.

**A restriction on the use of (10).** Replacing the label by the constant 1 charges $\nu\ln 2+O(d^{-1})$ in the sum. Indeed the profile has that harmonic mass and the signed pairs differ by only $O(2^{-D_v}/m)$ on this test. In particular the positive part of $Q-P$ alone cannot give the required estimate. There is a similar obstruction to adding arbitrary signed transfers along short internal paths. In harmonic units such a transfer has the form
$$
   c\left(\mathbf1_{x}-\alpha\mathbf1_{T^t x}\right),\qquad
   \alpha=\prod_{0\le i<t,\ T^i x\text{ odd}}
              \frac{3T^i x}{3T^i x+1}
$$
where $\mathbf1_z$ denotes the unit point mass at $z$. Its pairing with $W_L$ is zero, and its pairing with 1 is bounded in absolute value by $|c|\sum_{i<t}1/(3T^i x)$. Transfers staying above $R$ with $\sum |c|t=o(R)$ preserve the positive lower bound against 1. A proof by removing the positive part must therefore use known low labels, enough real correction, or a distinct estimate on the actual label. This is why the cancellation does not establish the requested upper by itself.

## 5. Finite tests

The [integer replay](checks/adjacent_lifts.py) evaluates (5) and the two equalities in (1) separately at $K=n$, for both date choices, without computing any long orbit. The merger event is monotone in $K$. At $n=11,J=1$ there are 436 successful pairs out of 2,048 for $D=54$ and 492 for the adaptive choice. These fractions are far from one at this small precision. The comparison errors above are asymptotic.

At $m=7,D=5,J=1,K=2$ the inputs 216 and 440 meet at 47. The actual prefixes stay through 440. With cap 440 the first exits are both at 593, at dates 24 and 25 with 16 odd departures each. The script checks (2) by rational arithmetic. At the same comparison dates the $3x-1$ outputs are 5 and 136, while the $3x+5$ outputs are 157 and 50. With a stop planted at 216, only one prefix sees the stop, so the equality of the exit observations need no longer hold. A fixed planted stop far below both compared prefixes would preserve the pairing, and that is another reason to retain genuine low-label information in (10).
