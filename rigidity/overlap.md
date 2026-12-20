# Why aligned recurrences fail to give a sliding recurrence

[Checker](checks/overlap.py) · [Finite record](evidence/overlap.json) · [Handoff](handoffs/overlap.json)

**Target.** At some unbounded sequence $d=2^r$, with $X=64d$, find a field and coefficients $(p_0,\ldots,p_{d-1})\ne0$ such that

$$
 \sum_{j<d}p_j f(da+\alpha+j)=0
 \quad(64\le a<128,\ 0\le\alpha<d).
$$

The first $d$ columns of $H_X$ would then have deficient rank. The [local theorem](hankel-windows.md) makes this sufficient for the corresponding official step using $c_{3X}$ for cycles, $b_L$ for escape with an adaptive $L\ge3X$, or both for the reaches-one bit.

**Construction under test.** Iterate $r$ shortcuts on $da+u$. For $0\le u<3d$ the result has the form $3^s a+b$ where $s$ counts the odd steps. At most $3\binom rs$ inputs have a given $s$, and $0\le b<4\cdot 3^s$ for $3x+1$. The second bound follows by pulling the additive offsets back through the $r$ steps, or by summing each odd contribution $3^{s-s_i}2^{i-r}$ for zero-based step $i$ and cumulative odd count $s_i$. Thus many columns of the entire aligned array are identical whenever the label is invariant along those paths. In particular one gets short descriptions of each shifted row space. The missing inference is that the intersections of their right kernels remain nonzero. This inference fails even for the exact $3x+1$ arithmetic on all the binary paths used.

## One planted break gives the sharp obstruction

Let $g_m(n)$ indicate that the orbit avoids $m$. This is the [campaign's planted-label test](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-894778560c). For $m=3$ all predecessors of 3 and its doubles arise by doubling, since an odd shortcut is 2 modulo 3. As $T3=5$ reaches 1 without returning to 3,

$$
 g_3(n)=1-\mathbf1_{n\in\{3\cdot2^j:j\ge0\}}.
$$

The sole failure of exact invariance is at 3. For every input in the array all of its first $r$ steps stay at least 64, using $Tn\ge n/2$.

There is exactly one zero in $[X,2X+d)$, at $96d$. For a fixed phase $\alpha$ the $64\times d$ matrix therefore has all rows equal to the all-ones vector except for one row with a 0 in coordinate $-\alpha\bmod d$. Over **every field** its right kernel is exactly

$$
 \left\{p:\sum_jp_j=0,\quad p_{-\alpha\bmod d}=0\right\}.
$$

Stack any $h\ge1$ distinct phases. The rank is exactly $\min(d,1+h)$. Every $d-2$ phases admit a common nonzero filter for $d\ge4$, yet every $d-1$ phases already have trivial common kernel. The aligned array with $0\le u<3d$ itself has rank at most four. Its entire exceptional set here comprises three entries.

This is also a counterexample to replacing the common-kernel test by a bound on the description length of the whole sequence of kernels. The rule assigning the exceptional coordinate to a phase is just negation modulo $d$.

## Controls with unit witnesses and no planted break

The spike above has no zero at a unit. There are two useful stronger tests.

* For $g_5$ the only broken edge is $5\mapsto8$. Both labels occur at units in the required interval. Take $5X/4$ and $85X/64$, since $T(85)=128$. All $r$-step paths used by the aligned compression avoid 5, and the five propagation identities hold locally. The [local theorem](hankel-windows.md#1-the-local-lemma) uses just those five identities there, so the stack has rank $d$ over every field. This example keeps the positive sign, the exact multiplier and the unit witnesses.
* For $3x-1$, use the genuine reaches-one label. There is a cycle $5\to7\to10\to5$ and $43\to64\to\cdots\to1$. The unit witnesses $5X/4$ and $43X/32$ lie in the interval. The same local proof works with all offsets in the five identities negated, since reflection of the index intertwines the two signed maps. To see the interval check directly, write each reflected pair as $(pt-a,qt-b)$. The number of usable indices is at least $X/12-(2d)/2-2\ge2(2d-1)$ for $X\ge512$. Indeed $b/q-a/p\ge-1$ and floor and ceiling each cost less than 1 with the endpoint terms included. Extend a hypothetical recurrence on the positive interval first, then reflect that two-sided extension to get the original five identities everywhere. Hence the full stacked rank conclusion persists for a globally invariant label. Both witnessing trajectories are also inside $[1,3X]$, so the same argument holds for the computable cycle label.

For $3x+5$ the indicator of multiples of 5 gives a positive test for the construction. Every phase has the common filter $1-S^5$ and the stack has rank exactly 5 for $d\ge8$ by the five distinct residue columns. Changing the constant changes the propagation identities.

## What survives and where to look

The aligned representation is useful for **simultaneous** linear systems. For each $a$ write $v_a(u)=f(da+u)$. The exact remaining condition is that all middle coefficient blocks of the products

$$
 \left(\sum_{u=0}^{2d-2}v_a(u)z^u\right)
 \left(\sum_{j=0}^{d-1}p_jz^{d-1-j}\right)
$$

vanish in degrees $d-1$ through $2d-2$. The first polynomial can be stored by normalized columns. The multiplication imposes all phases, including the single translating hole that defeated separate recurrences. A viable compression must use how the boundary values $f(3^s a+b)$ are computed. For $g_5$ their source is the break at 5. A route using only paths stopped before reaching the source cannot distinguish the planted case. For $3x-1$ the obstruction is a genuine second closed component. Even exact first-hit data must separate that control using the positive shift.

The [integer replay](checks/overlap.py) checks 24 cases over $\mathbb F_2$ and all 255 nonempty phase subsets for the spike at $d=8$. At $d=256$, rank 256 first appears after 255 successive phases for $g_3$, after five for $g_5$ and $b_{3X}$, and after four for the $3x-1$ cycle control. The $3x+1$ cycle control has rank 1 throughout the tested range. The finite data contain no bound for untested scales.
