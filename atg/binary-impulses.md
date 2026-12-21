# Small grouped first terms from large binary valuations

**Finite cap upper, boundedness only.** The pulse can be chosen so that the entire first period in the [trit test](finite-flux.md) has signed cost $O(3^{-n})$ from above, without testing a single trajectory for boundedness. A binary formula describes the remaining terms. The unweighted mean penalty is still too large. A direct obstruction below shows why the same pulse alone will not make both costs small.

## 1. First-block crossing formula

Set $q=3^{n-1}$, $Q=3q$, $n\ge2$, $L\ge2Q$. For an odd representative $1\le x<2q$ take
$$
  g_x(u)=q\mathbf1_{u\equiv x\bmod q},\qquad
  z=(3x+1)/2,\qquad
  x_m=x+2qm\quad(m=0,1,\ldots).
$$
Use $A$ for the [fair inverse operator](trit-flux.md#1-the-upper-bound) and $Uu=(3u+1)/2^{v_2(3u+1)}$ on positive odds. Write the positions of ones in the binary expansion in $\mathbb Z_2$ of $-z/Q$ as
$$
       b_1<b_2<\cdots,\qquad
       m_i=\sum_{a<i}2^{b_a}\quad(i\ge1).
$$
Positions start at 0. The expansion is infinite because $0<z<Q$. The predecessor of the $i$th selected odd output is $x_{m_i}$.

In fact $Ux_m<Q$ exactly for $m=m_i$. To see this, with $b=v_2(z+Qm)$ the output equals $(z+Qm)/2^b$. The condition is exactly $0\le m<2^b$. On this range the necessary congruence makes $m$ the low $b$ bits of $-z/Q$. Exactness of the valuation is precisely that the next bit of $-z/Q$ is one. Equality with $Q$ is impossible because $3\nmid Ux_m$.

Let $W_L$ be the [finite-cap product](finite-flux.md#1-statement). Put
$$
  S_x=\sum_{\substack{1\le y<Q\\y\ {\rm odd}}}
            (Ag_x-g_x)(y)W_L(y)/y .
$$
Then
$$
 \boxed{\quad
 S_x=\sum_{i\ge2}
       \frac q{x_{m_i}}\,w(x_{m_i}) W_L(Ux_{m_i})
       -\mathbf1_{x<q}\frac q{x_1}W_L(x_1),
 \quad w(u)=\frac{3u}{3u+1}. \quad}                              \tag{1}
$$
Here $x_1=x+2q$ denotes the copy with $m=1$. Each inverse contribution is exactly $q\,w(x_m)W_L(Ux_m)/x_m$, including for extremely large copies outside the cap. The term at $m=0$ cancels against the first subtracted value, because $Tx=z<Q$ and the following halvings are internal. The only other subtracted point is $x_1$ for $x<q$. All sums converge absolutely since $m_i$ at least doubles from each positive member to the next.

If $x<q$ and $b_1=0$, then $m_2=1$ and the term at $i=2$ cancels the last term in (1) exactly. Indeed $Tx_1=z+Q<2Q$. Thus with
$$
 J(x)=
 \begin{cases}
  b_2,& x<q,\ b_1=0,\\
  b_1,&\text{otherwise},
 \end{cases}
$$
we obtain
$$
 \boxed{\quad
 S_x\le2^{-J(x)}
    -\mathbf1_{x<q,\ b_1>0}\frac{q}{x_1}W_L(x_1).
 \quad}                                                         \tag{2}
$$
After the indicated cancellation the first positive index $m_i$ is at least $2^{J(x)}$ and each coefficient is at most $1/(2m_i)$. This proves (2). In particular after collecting just the internal matching terms the **sum of positive parts** is also at most $2^{-J(x)}$. The proof does not charge any negative value at an unknown exit as though it were known to be positive.

## 2. An explicit choice at every depth

Take the largest $t\ge1$ with $4^t\le Q$ and set
$$
      x=(4^t-1)/3,\qquad z=2^{2t-1}.
$$
Then $x<q$, $b_1=2t-1>0$, $J(x)=b_1$ and the positive cost in (2) is less than $8/Q$. This $x$ goes to 1. Its first translated copy has odd image $Q+2^{2t-1}$ and
$$
 S_x\le 8/Q-\frac{Q}{2Q+4^t}\,W_L(Q+2^{2t-1}).                   \tag{3}
$$
This includes the exact weight of the odd departure. There is no premise about the fate of the translated copy.

## 3. Why the independent positive charges cannot suffice

For a signed trit function $g$ of period $q$ and mean one, set $h=Ag-g$. On the common ring let $\|h\|_1=\langle|h|\rangle$. Treating the positive impulses independently via the bound in (2) would pay
$$
        P(g)=q^{-1}\sum_{1\le x<2q,\ x\ {\rm odd}}
                             g(x)_+ 2^{-J(x)}.
$$
For **every** such $g$,
$$
        \boxed{\qquad 544 P(g)+16\|h\|_1\ \ge\ 1.\qquad}          \tag{4}
$$
This obstructs even a mean penalty with coefficient one combined with this particular method of upper bounding the positive charges. It does not obstruct keeping the signed first sum, using sharper endpoint estimates, or cancelling contributions from different starting residues.

To prove it let $P$ be projection from modulus $Q$ to modulus $q$ by averaging the three lifts. The positive operator $P A$ on densities pushes a trit input $x$ to
$$
           (3x+1)2^{-e}\pmod q,\qquad \Pr(e=j)=2^{-j}.
$$
It preserves total mass. Put $H=\{x:J(x)\ge6\}$ using the unique odd representative. The single choice $e=4$ maps **every** $x\in H$ out of $H$. Indeed either $64\mid z$ or, in the second-bit case, $64\mid z+Q$. In the latter case $b_1=0$ so $-z/Q\equiv 1\bmod 64$. Select $Z=z$ or $Z=z+Q$ accordingly. Since $0<Z<2Q=6q$, we have
$$
      t=Z/8\in(0,q),\qquad 8\mid t .
$$
The output has odd representative $t+q>q$. Its $J$ is the valuation of $(3t+Q+1)/2$, at most one since $Q\equiv1,3\bmod8$. The probability of this move is $1/16$.

Write $M=\langle g_+\rangle\ge1$ and $a=\langle\mathbf1_{H^c}g_+\rangle$. Positivity gives $P A(g_+)\ge(P A g)_+$, and $\|(P A g)_+-g_+\|_1\le\|h\|_1$. In particular mass transported into $H$ is at least $M-a-\|h\|_1$. As the total remains $M$, the outgoing mass into $H^c$ is at most $a+\|h\|_1$. It is at least $(M-a)/16$ by the fixed branch. Thus $1\le17a+16\|h\|_1$. On $H^c$ the price is at least $1/32$, proving (4).

The [mixed spectral penalties](spectral-penalty.md) each dominate the mean absolute norm up to their indicated factors. Therefore a sequence with any of those penalties vanishing also requires $\|h\|_1\to0$. The independent-impulse upper $P(g)$ cannot vanish along that sequence. A promising trial would need to use **cross-residue cancellation** at the actual positive outputs. The obstruction concerns the particular upper $P(g)$ only.

The obstruction persists for the **exact** positive charge after the two explicit cancellations in (1), pricing the remaining $W_L(Ux_m)$ by one separately for each impulse. Call that charge $P_*(x)$. Its first remaining $m$ is $2^{J(x)}$ or $1+2^{J(x)}$. In the latter case $J(x)\ge1$. Since $x<2q$ and $w\ge3/4$, already this term gives
$$
       \tfrac18\,2^{-J(x)}\le P_*(x)\le 2^{-J(x)}.
$$
Consequently for $P_*(g)=q^{-1}\sum_x g(x)_+P_*(x)$,
$$
        4352 P_*(g)+16\|h\|_1\ \ge\ 1 .
$$
This lower bound does **not** apply to the positive part of the combined residual in the linear program. That program can cancel contributions from different residues before taking any positive part.

## 4. Replays and implications

[Exact checks](binary_impulses.py) · [Outputs](binary-impulses.json) · [Handoff](handoffs/binary-impulses.json)

For every odd representative at $2\le n\le6$ the code reconstructs the positions of the one bits, sums one complete period of the exponents with its infinite geometric continuation, verifies the positive-charge estimates, and checks the branch $e=4$. At $Q=729$ the choice in §2 uses $x=85$. Its charge after cancellation lies in $[0.005962,0.005963)$, while the smallest among all 243 representatives lies in $[0.001490,0.001491)$. These computations use rational numbers throughout.

Mali's local combined search for *Collatz inverse trit impulses binary valuations* gave no direct match for the price obstruction. The inverse law and weight transfer are the [positive trace identities](../inverse/harmonic-trace.md#1-local-rewards-use-the-same-positive-integer-at-both-places). In particular the congruence in (1) uses the odd rule $3x+1$. It changes for either $3x-1$ or $3x+5$. The prescribed $x=5$ at $Q=27$ no longer goes in one odd step to 1 under either alteration, or under the [ray planted at 5](finite-flux.md#7-checks-and-related-work).

The previous [finite upper](finite-flux.md) has two costs, the signed first period and the remaining tail. Equations (2)–(3) make only the first one small from above. A construction making the sum vanish for $X=2^k$, $N=X/32$, $L\ge3X$ and unbounded $k$ would force the actual normalized squared late error to vanish. The integral rank-$N/16$ approximation adds a vanishing norm error at zero denominator and divisible-error exponents, and the [Lean late criterion](../research/late.md) gives boundedness. No small total cost is established here.
