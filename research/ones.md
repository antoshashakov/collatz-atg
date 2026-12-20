# The rank-one criterion, including the cap quantifiers

[Counting in Lean](../lean/ATG/RelativeError.lean) · [Mazur application in Lean](../lean/ATG/OnesError.lean) · [Axiom reports](../lean/axioms.txt) · [Research record](handoffs/ones.json)

**Checked claim.** For $X\ge32$, $N=\lfloor X/32\rfloor$, set

$$
 E_X(b)=\sum_{0\le i<X}\sum_{0\le j<N}(1-b(X+i+j))^2
       =\|H_X(b)-\mathbf J\|_F^2 .
$$

Here $b$ is a binary orbit label and $\mathbf J$ is all ones. It has rank one, needs no denominator, and uses no divisible correction. The statement is about this specified matrix. A freely chosen rank-one representative could instead have the wrong bit. The crossing and height conventions are the [two finite tests](../lean/ATG/FiniteLabels.lean).

| Label and checked hypothesis | Conclusion |
|---|---|
| For every $\epsilon>0$ and $M$, some $X\ge M$ has $E_X(f)\le\epsilon XN$, for true reaches-one $f$. | Both official steps |
| For every $\epsilon>0$ and $M$, some $X\ge M$, $L\ge3X$ have $E_X(b_L)\le\epsilon XN$. | No divergent orbit |
| For every $\epsilon>0$ and $M$, some $X\ge M$ has **arbitrarily large** $L$ with $E_X(c_L)\le\epsilon XN$. | No nontrivial cycle |

In the last line $X$ is fixed before the cap threshold is supplied. The [separate transfer using a clock and trit estimate](../atg/linear-anchors.md#6-repetition-and-a-cap-of-3x-for-the-relative-error-test) explains a paper route to taking $L=3X$ directly. That extra step is outside this Lean result.

## A finite estimate with no unknown constants

Let $K\ge32$ be an integer and $X\ge K^2$. Let $s$ be any set of failed positive inputs through $X$. Suppose $b(2z)=b(z)$ for $1\le z<X$. Then

$$
 4K^4 E_X(b)\le X^2\quad\Longrightarrow\quad K|s|\le3X. \tag{1}
$$

Write $a$ for the number of failed inputs in $[X,2X)$. Discard the first $\lfloor X/K\rfloor$ starts. Every remaining start $y$ in $s$ has $Ky>X$ and $2^{K-1}\ge K$. Its first doubling into the octave takes fewer than $K$ steps. The image and the count of doublings recover $y$, hence $|s|\le X/K+Ka$. This uses only powers of two before reaching the octave.

Set $B=\lfloor X/K^2\rfloor\ge1$. For each failure at $X+i$ with $i\ge B$, use the $B$ distinct entries with row $i-j$ and column $j$ for $0\le j<B$. All are in the rectangular matrix because $B\le N$. The pair of indices recovers $i$, so there is no double counting. It follows that $Ba\le B^2+E_X$. Since $X\le2K^2B$, the premise of (1) gives $E_X\le B^2$, hence $a\le2B$. This proves (1). The Lean files encode the count by an explicit set of pairs and prove its equality with the real squared norm.

## Where a single orbit enters

The [formal positive predecessor theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Collatz/Ledger/MazurPredecessorDensity.lean) and [basin bridge](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Collatz/Ledger/BasinDensityBridge.lean) give a fixed $\delta>0$ of failed inputs in every sufficiently large prefix if one of the corresponding assertions fails. For the stay label use the [unbounded-orbit version](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Collatz/Ledger/BoundedOrbitDensity.lean). Each such start must exit every finite cap. For the cycle label use the positive mass of **bounded** orbits avoiding 1. The predecessors of a sufficiently late point on a putative bad cycle are all of this type. Finitely many bounded starts in a chosen prefix have a finite common cap. Increasing the cap past that height retains every one of them. This explains the quantifier in the third row.

Choose $K$ with $\delta K>3$ and take $\epsilon=1/(4K^4)$. Either small-error premise contradicts (1) on the corresponding failed prefix. The argument never asks for an effective value of $\delta$.

## What an upper construction has to do

The [stopped comparison](anchors.md) and its [linear extension](../atg/linear-anchors.md) bound this error using weighted samples with a prescribed initial climb. They reduce the list of required inputs. Vanishing of their weighted failure rate is open. A choice of all ones on untested references would assume the needed step. A positive density of failures at a fixed cap can instead record normal high excursions of a bounded orbit, which is why the stay hypothesis may choose a larger cap.
