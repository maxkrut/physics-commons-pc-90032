# PC-90032 · Boundary control at exactly two transit times

**Scope of this record.** I worked on several problems in the same Codex session. I cannot publish the full session because it contains private conversations and unrelated work. [trajectory.jsonl](trajectory.jsonl) is a redacted selection. It contains mathematical inputs, program outputs and English summaries of assistant updates. My messages are represented by uniform placeholders. Some exchanges are omitted entirely.

**How to read the files.** Events are dated 13 December 2026 in UTC. The timestamps identify recorded operations. Items sharing a timestamp can be excerpts from one operation. Topic labels and English summaries are editorial. Each source reference lists the corresponding line numbers in order, with gaps allowed. The excerpts can omit surrounding code. Document labels ending in “draft” or “simulation output” identify preliminary work outside the pinned tree. This note reconstructs the mathematical argument. Section 6 and the accompanying scripts are separate follow-up checks made on 14 December 2026.

Pinned source revision for issue #719 — ee70b8502bbc569479943a6cc4d2bcae5e908c95.

## Question and proposed answer

For $u_t+u_x=\varepsilon u_{xx}$ on $(0,1)$, put the control at $x=0$ and impose zero data at $x=1$. Let $C_\varepsilon(2)$ be the optimal cost of reaching zero at time two per unit of initial $L^2$ norm. For the operator $\mathcal A$ on $L^2(0,\infty)$ with kernel $\operatorname{Ai}(X+U)$, set $h=\|\mathcal A\|_{\rm op}$. The proposed result is

$$
\lim_{\varepsilon\downarrow0} C_\varepsilon(2)
=\frac{h}{\sqrt{1-h^2}}
\le \frac{1}{\sqrt{6\pi\sqrt3-1}}<0.178.
$$

The decimal is an upper bound. The exact limiting expression depends on the operator norm.

## 1. Why the first estimate was insufficient

The first calculation used the first $N=\lfloor(8\varepsilon)^{-1}\rfloor$ adjoint modes. With $\lambda_n=(4\varepsilon)^{-1}+\varepsilon\pi^2n^2$, the observed trace is $y(t)=\sum b_ne^{-\lambda_nt}$. The half-line Gram matrix has entries $G_{ij}=1/(\lambda_i+\lambda_j)$. The Cauchy determinant identity gives

$$
(G^{-1})_{ii}=2\lambda_i\prod_{j\ne i}
\left(\frac{\lambda_i+\lambda_j}{\lambda_i-\lambda_j}\right)^2.
$$

This bounds cancellation within the restricted family. Modes beyond $N$ can interact with the observed low modes. The full estimate therefore needs a constant independent of the number of terms in an arbitrary finite sum.

## 2. Transfer the terminal field and the unobserved trace to one input

Use adjoint observability as in arXiv:2609.35355, Proposition 2.1 and §2.2. The observable is $y(t)=\varepsilon v_x(t,0)$ for $v_t=v_x+\varepsilon v_{xx}$ with homogeneous Dirichlet conditions. Its Laplace transform for a finite sum is $Y(z)=\sum b_n/(z+\lambda_n)$. Put

$$
H(z)=\frac{\sqrt{1+4\varepsilon z}}{2\varepsilon},
\quad F(z)=\frac{\sinh H(z)}{H(z)},
\quad B(z)=\frac{F(-z)}{F(z)}
=\prod_n\frac{\lambda_n-z}{\lambda_n+z}.
$$

The zeros of the finite products cancel the reflected poles of $Y(-z)$. On the imaginary axis each factor has modulus one. Plancherel and passage to the limit give an isometric involution on the closed exponential span, with transformed trace $G(z)=B(z)Y(-z)$. Here $G(z)$ denotes a Laplace transform, distinct from the earlier finite Gram matrix.

For $s=\varepsilon^{-2/3}$, let $q(U)=s^{-1/2}g(U/s)$ where $g$ is the reflected trace. Use the upward contour $\zeta=-1/2-|b|/3+ib$ and set

$$
M_\varepsilon(\zeta)=e^{2s\zeta}B(s\zeta),\qquad
P_x(z)=e^{-x/(2\varepsilon)}\frac{\sinh(xH(z))}{\varepsilon H(z)} .
$$

At $-\lambda_n$ the multiplier $P_x$ converts the observed coefficient into the corresponding spatial mode. Taking residues for finite sums first gives two integral kernels. Both contain $M_\varepsilon e^{U\zeta}d\zeta/(2\pi i)$. The extra factor is $e^{X\zeta}$ for the trace tail $T_\varepsilon$ and $\mathbf1_{0<X<s}P_{X/s}(s\zeta)$ for the terminal state $S_\varepsilon$. Unitarity gives

$$
\|y\|_{L^2(0,2)}^2=\|q\|_2^2-\|T_\varepsilon q\|_2^2,\qquad
\|v(2)\|_2^2=\|S_\varepsilon q\|_2^2 .
$$

## 3. Origin of the cubic term

At time two the linear term in $2s\zeta+H(-s\zeta)-H(s\zeta)$ cancels. The quadratic terms cancel by symmetry. The cubic term is $-4\varepsilon^2s^3\zeta^3$. Choosing $\varepsilon^2s^3=1$ leaves $-4\zeta^3$ in the limit. The terminal multiplier tends to $e^{X\zeta}$ for fixed $X>0$.

The pointwise expansion alone cannot justify integrating along the whole contour. In §3 of the submitted proof, $p=1/2+|b|/3$, $R=4\varepsilon sp$ and $W=4\varepsilon s|b|$. The inequalities $W\le3R$ everywhere and $W\ge2R$ for $|b|\ge3$ give separate bounds on the central and outer portions. The resulting estimates are

$$
|M_\varepsilon|\le Ce^{-c|b|},\qquad
|M_\varepsilon P_{X/s}|\le Ce^{-c(|b|+X)}.
$$

Together with $|e^{U\zeta}|\le e^{-U/2}$ they give a square-integrable majorant for the kernels. Both operators converge in Hilbert–Schmidt norm to $K$ with kernel $k(X+U)$, where

$$
k(t)=\frac1{2\pi i}\int_\Gamma e^{t\zeta-4\zeta^3}\,d\zeta
=12^{-1/3}\operatorname{Ai}(t/12^{1/3}).
$$

A unitary dilation gives $\|K\|_{\rm op}=h$. For $f=\operatorname{Ai}$, integrating $f''=tf$ against $f$ and $tf'$ yields $3\int_0^\infty tf^2=-f(0)f'(0)$. Thus $h^2\le1/(6\pi\sqrt3)<1$. The strict inequality controls the denominator of the observability ratio. At each fixed viscosity, sine approximation of the weighted initial datum in the Dirichlet graph norm extends the upper bound to the duality class.

## 4. Why the upper bound is sharp in operator norm

Let $\Pi_\varepsilon$ project onto the dilated closed exponential span. The Cauchy determinant quotient gives, for fixed $a>0$,

$$
\|(1-\Pi_\varepsilon)e^{-aU}\|_2^2
=\frac{|B(sa)|^2}{2a},\qquad
\log |B(sa)|=-2sa-4a^3+o(1).
$$

The distance tends to zero. These exponentials have dense span by uniqueness of the Laplace transform. Hence $\Pi_\varepsilon$ tends strongly to the identity. Test the ratio on normalized projections of an arbitrary unit vector $q$. The limiting ratio is $\|Kq\|/\sqrt{1-\|Kq\|^2}$. Taking the supremum gives the matching lower bound.

## 5. Numerical history and corrections

All times below are UTC on 13 December 2026. A separate local replay on 14 December is identified explicitly.

| Time | Recorded step | Significance |
|---|---|---|
| 08:49:25 | Finite adjoint-mode calculation | Identifies the restricted Gram argument. |
| 09:04:26 | Observability reference | Establishes the source of the dual formulation. |
| 09:08:09–09:09:24 | Reflection, two kernels, contour bounds and projection | The derivation is present before the final numerical tests. |
| 09:10:31–09:10:34 | First residue comparison, 60 and 72 poles | The truncation-sensitivity test failed at tolerance $10^{-14}$. |
| 09:10:40–09:10:45 | Increased to 96 and 112 poles | The tolerance stayed fixed. The largest discrepancy between quadrature and the pole sum was $2.847\cdot10^{-12}$. |
| 09:11:09–09:11:56 | Refined the origin check with Simpson integration | Both evaluations of $k(0)$ gave $0.1550727861549$ to the displayed precision. |

**Replay.** For $q(U)=e^{-U}$, the comparisons use $m=4,6,8$, $\varepsilon=m^{-3}$, $X=1/8,1/2,1,2$ and both kernels. Reapplying the final summation routine with the old cutoffs failed in 8 of 24 cases. With the new cutoffs all 24 passed. The two cutoff sums agreed at the routine's floating-point output precision. The separate quadrature tolerance was $2\cdot10^{-9}$. Twelve finite Gram determinant identities and the cubic coefficient also passed exact rational tests.

The command `python -I -B check.py` reproduced the recorded output. The checks test normalizations and finite cases. The uniform estimates, density argument and proposed limit require mathematical review.

## 6. Additional audit of the cutoffs and quadrature

This supplement was run on 14 December 2026. The code calls the pinned pole sum with five truncations and the contour integral with two panel counts. The historical threshold stays at $10^{-14}$ for the truncation test.

| Diagnostic | Result of this replay |
|---|---|
| 60 versus 72 poles | Eight failures, all at $m=8$ |
| 96 versus 112 poles | All 24 pass |
| 112 versus 144 poles | The returned binary floating-point values agree in every case |
| 8,192 versus 16,384 Simpson panels | Largest change about $2.67\cdot10^{-12}$ |
| 16,384 panels versus 144 poles | Largest discrepancy about $1.78\cdot10^{-13}$ |

The historical failure is significant. For example, the 60/72 gap at $m=8$, $X=1/8$ for the tail exceeds 11. The pole terms can have large alternating contributions. A small change in the final rounded output on later refinements does not supply a rigorous bound on the omitted infinite tail.

A separate rational check rounds the analytic bound. Machin's identity gives $\pi=16\arctan(1/5)-4\arctan(1/239)$. An even number of terms in the first alternating series gives a lower bound, and an odd number in the second gives an upper bound. Together with $1.732^2<3$ these imply $(6\pi\sqrt3-1)(0.178)^2>1$. This last inequality is independent of the kernel quadrature.

### Reproduce

Run the following command from the folder containing this note. Replace CHECKOUT with the root of the pinned PC-90032 source tree. Python 3.10 or later suffices.

~~~text
python -I -B refinement.py CHECKOUT
~~~

Compare [refinement.txt](refinement.txt) with the output of [refinement.py](refinement.py). The 24 rows retain the kernel, scale and space coordinate for each pair of cutoffs. The original code returns a float after high-precision summation. The refined tests reuse that implementation. The analytic passage to the limit requires separate review.
