# One primitive frequency band for the odd-step density

**Paper theorem for boundedness.** Keep the odd map $U$, shortcut $T$, fair trit density $\rho_n$, signed sources $u_j$ and defect $\delta=\sum_C\delta_C$ from [the all-lifts argument](alternating-trace.md). Here the input has exactly $n$ odd departures. The [shortcut-clock alternative](shortcut-trace.md) uses $n$ binary steps.

[Replay](checks/shortcut_trace.py) · [Data](evidence/shortcut_trace.json) · [Handoff](handoffs/primitive-trace.json)

## 1. A sign with finite memory

Fix $h\ge2$, put $c_h=2-2^{-h}$ and $\gamma=\log_2 3$. Inspect the parities of $y,Ty,\ldots,T^{h-1}y$. If none is odd, put $\phi_h(y)=0$. Otherwise, if the last odd is $T^{h-j}y$, put
$$
 \phi_h(y)=(1-2^{j-1-h})(-1)^{T^h y+1}.
$$
The function $y\mapsto\phi_h(T^D y)$ has period $2^{D+h+1}$ and flips sign under adding $2^{D+h}$. Indeed this addition preserves the first $D+h$ parities and changes the next one. Therefore all its Fourier coefficients are at **odd numerators** over that period. At $h=2,D=0$, the values in order on residues $0,\ldots,7$ are $(0,2,-3,-3,0,-2,3,3)/4$.

For $x$ odd and $t\ge1$ define $\xi_x(t)$ by looking at the distance $j$ from $t$ to the preceding odd departure of $x$. Use
$$
 \xi_x(t)=
 \begin{cases}
  (1-2^{j-1-h})(-1)^{T^t x+1},&j\le h,\\
  0,&j>h .
 \end{cases}
$$
For any complete odd gap of length $e$, summing over the positions **after** its starting odd through and including its ending odd gives
$$
 \sum \xi_x(t)=c_h-\min(e,h+1).                       \tag{1}
$$
For $e\le h$ the first $e-1$ terms are negative and the last positive. Summing the geometric weights gives $2-e-2^{-h}$. For $e>h$ only the first $h$ terms survive, all negative, of sum $1-h-2^{-h}$. Thus (1) is bounded independently of $e$. Incomplete gaps at the ends cost at most $h$ each. For $s\ge1$ we have $\phi_h(T^{s+D}x)=\xi_x(s+D+h)$.

For $m=\lfloor\sqrt n\rfloor$ define the finite test
$$
 V_{n,D}=\frac1n\sum_{1\le y\le3^n}\frac{\rho_n(y)-\rho_m(y)}y\,
                   \phi_h(T^D y).
 \tag{2}
$$

## 2. How far the test can move

For any fixed $h\ge2$ and $D_n=o(n)$,
$$
 (c_h-\gamma)\delta
 \le\liminf V_{n,D_n}\le\limsup V_{n,D_n}\le(c_h-1)\delta .
 \tag{3}
$$
Now let $D_n=\lfloor\kappa n\rfloor$ with $0\le\kappa<1$. Average over $N\le n<N+L$ with $L\to\infty$, $L=o(N)$. Then
$$
 \boxed{\quad
 \liminf\frac1L\sum_{n=N}^{N+L-1} V_{n,D_n}
 \ \ge\
 \left(c_h-\gamma-\left[c_h-1-\frac{c_h-\gamma}{h+1}\right]\kappa\right)\delta .
 \quad}                                             \tag{4}
$$
For example at $h=7$ this gives strict detection through any fixed $\kappa<0.43262$ if $\delta>0$. For **every** fixed $\kappa\ge0$ and $h\ge4$ we also have
$$
 \liminf_{\substack{N\to\infty\\ M/N\to\infty}}
 \frac1{\ln(M/N)}\sum_{n=N}^M\frac{V_{n,D_n}}n
 \ge\left(\frac{c_h-1}{\gamma}-(\gamma-1)\right)\delta .
 \tag{5}
$$
The coefficient in (5) is positive already for $h=4$. Each signed upper of $o(1)$ in a positive-coefficient case would imply $\delta=0$, hence `noDivergentOrbit` by [the cap comparison](../inverse/harmonic-trace.md#4-upper-estimate-on-the-true-cap-error). These upper estimates are open.

## 3. Proof with the signed sources

Write $E_l(x)=\sum_{i<l}e(U^i x)$, setting $E_l=0$ for $l\le0$. In (2) one has, uniformly for all $D$,
$$
 V_{n,D}
 =\sum_{j,x}u_j(x)W_\infty(x)
        \frac1n\sum_{t=1}^{E_{n-1-j}(x)}\xi_x(t+D+h)+o(1).           \tag{6}
$$
Here are the details. Telescope the difference $\rho_n-\rho_m$ as in [§2 of the alternating trace](alternating-trace.md#2-every-positive-extension-and-a-summable-signed-source). For $m\le i<n$, above $q_i=3^{i+1}$ through $3^n$, the sum of $|D_i|$ costs $O_A(n(1+i)^{-A})$ by covering with octaves and using the full-period trit estimate. The cut part is $B c_{i-1}+v_i$. All $v_i$ cost a bounded amount before normalization. One may restore the dates $1\le i<m$ of $B c_{i-1}$ at cost $O(m)$, since each source contributes over at most $E_m(x)\le2m+\log_2 x$ shortcut positions and the sources have all log moments.

The operator $B$ visits the output list of each odd gap in reverse order, which does not change its sum. Weight $W_{i+1}(x)$ on the gap from $U^i x$ can be replaced by $W_\infty(x)$ with total normalized error $o(1)$ as in [the proof of (7)](alternating-trace.md#4-shifts-in-the-gap-sum). This proves (6), including vanishing of all bounded sources.

For $D=o(n)$, translating a sum back by $D+h$ costs at most $2(D+h)$. By (1), a fixed phase offset now changes the sum by $O_{x,j,h}(1)$, even when the last discrepancy involves a huge gap. Consequently one can group (6) by class with nonnegative charge $\delta_C$. For each chosen odd ray $b_C$ the total over $n$ complete gaps lies between $c_h n-E_n(b_C)$ and $(c_h-1)n$. The bound $E_n(b_C)\le\gamma n+o_{b_C}(n)$ from [the elementary clock estimate](alternating-trace.md#4-shifts-in-the-gap-sum) proves (3).

For general $D_n$, grouping by class is valid after the averaging in (4) or (5). Here the sum for a fixed source agrees after a finite prefix with its ray up to a fixed translation in shortcut time. Moving the lower endpoint by this amount costs $O_{j,x,h}(1)$. The upper endpoint may also have a fixed offset $d$ in the number of odd gaps. Its error is bounded by
$$
 O_{j,x,h}(1)+|E_{n+d}(b_C)-E_n(b_C)|.
$$
In (4), summing the absolute difference divided by $n$ costs at most $|d| E_{2N+|d|}(b_C)/N=O_{b_C,d}(1)$ before division by $L$. In (5), summing it divided by $n^2$ costs $O_{b_C,d}(1/N)$ by dyadic decomposition. The original normalized sums are dominated by $2+\log_2 x$. Choose the least odd representative in each class to get the same majorant there. The log moments justify grouping without any uniform bound on $d$.

## 4. Charging both endpoints

Fix an escaping ray, put $r=E_n/n$, and suppress a bounded shift $h$. The unshifted sum is at least $c_h n-E_n$. The removed first $D_n$ positions have sum at most $(c_h-1)D_n$ since that is the pointwise upper. The appended interval after $E_n$ has length $D_n$. By (1) its sum is at least
$$
 -D_n+c_h\max\left(\frac{D_n}{h+1},
               \frac{E_n+D_n}{\gamma}-n\right)-o(n).             \tag{7}
$$
Indeed every complete gap has average at least $c_h/(h+1)-1$. The unfinished gap has sum at least $-h$. Alternatively the number of completed gaps in this interval is at least $(E_n+D_n)/\gamma-n-o(n)$ by telescoping $\log_2 T^t x$ as in [the shortcut-clock estimate](shortcut-trace.md#6-the-two-endpoints-of-a-moved-test). Apply (1) to these gaps. This proves (7).

After division by $n$ the combined bound is
$$
 c_h(1-\kappa)-r+
 c_h\max\left(\frac{\kappa}{h+1},\frac{r+\kappa}{\gamma}-1\right)-o(1).
$$
The minimum over real $r$ occurs at equality of the two entries of the maximum since $c_h>\gamma$. Substitution gives (4). The threshold stated for $h=7$ is a sufficient shift, with no optimality claim among filters.

## 5. Every fixed linear displacement

For (5) work on a single escaping ray after the grouping of §3. Dropping the bounded $h$ shift costs $O_h(1/N)$ in the unnormalized weighted sum. A position $t$ receives the coefficient
$$
 w_t=\sum_{N\le n\le M}\frac{\mathbf1_{D_n<t\le D_n+E_n}}{n^2}.
$$
For each fixed $\epsilon>0$, at all sufficiently large $n$ on the ray we have $n\le E_n\le(\gamma+\epsilon)n$. Replace $E_n$ by these two bounds to sandwich $w_t$. For any fixed width $a>0$, summing $1/n^2$ over $\lfloor\kappa n\rfloor<t\le\lfloor\kappa n\rfloor+an$ without the date cut gives $a/t+O_{\kappa,a}(t^{-2})$ by interval summation. The date cut costs a total bounded error when replacing these weights by $(a/t)\mathbf1_{N\le t\le M}$ in sums against bounded functions, as in [the proof of (4) for the shortcut clock](shortcut-trace.md#6-the-two-endpoints-of-a-moved-test). For $\kappa=0$ the $n>M$ tail is $O(1/M)$ per position $t\le aM$.

Use the lower sandwich on positive terms and the upper sandwich on negative terms. With $\xi^-=\max(0,-\xi)$ the sum is bounded below by
$$
 \sum_{t=N}^M
  \frac{\xi_x(t)-(\gamma+\epsilon-1)\xi_x^-(t)}t-O_{\kappa,\epsilon}(1).
$$
Through $R$ positions there are $p\ge R/\gamma-o_x(R)$ odd outputs. The complete-gap estimate (1) yields a total at least $c_h p-R-O(h)$ for $\xi_x$. The sum of $\xi_x^-$ is at most $R-p$ since negative values occur only at even outputs. Apply partial summation to the combined lower bound. Divide by $\ln(M/N)$ and let $\epsilon$ tend to zero. This gives (5) after integration against the nonnegative component charges.

## 6. Checks and the open upper

The [verifier](checks/shortcut_trace.py) checks exact sign changes for $2\le h\le9$ and $0\le D\le3$ over the full half periods and checks (1) through $e=99$. It also checks the modulus-eight pattern explicitly. The [$3x-1$, $3x+5$ and planted controls](alternating-trace.md#6-replay-and-controls) apply to the transport step. The argument pays for arbitrarily large $e$ by truncation or averaging. It supplies no cancellation between $\rho_n$ and $\rho_m$ on the small positive representatives. The analogous [far-range truncation and conductor obstruction](shortcut-trace.md#7-a-direct-upper-on-the-far-range-and-a-resonance-obstruction) explain why Fourier support by itself gives no such upper.
