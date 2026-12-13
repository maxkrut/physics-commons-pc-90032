# Two transit times for boundary control of advection–diffusion

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

Candidate proof for [Physics Commons PC-90032](https://github.com/OpenRSI-Foundation/physics-commons/issues/689) · 13 December 2026 · For expert review

## Statement

Let $C_\varepsilon(T)$ be the optimal $L^2(0,T)$ null-control cost per unit $L^2(0,1)$ datum for
$u_t+u_x=\varepsilon u_{xx}$, with inlet control $u(t,0)=f(t)$ and $u(t,1)=0$.
Let $\mathcal A$ on $L^2(0,\infty)$ have kernel $\mathrm{Ai}(X+U)$ and put $h=\|\mathcal A\|_{\rm op}$. Then

$$
\boxed{\displaystyle
\lim_{\varepsilon\downarrow0} C_\varepsilon(2)
=\frac{h}{\sqrt{1-h^2}}
\le\frac{1}{\sqrt{6\pi\sqrt 3-1}}<0.178.}
$$

In particular the answer to the boundedness question is **yes**. Sections 1–5 suffice for the upper bound. Section 6 proves sharpness of the operator-norm expression, which is positive. The decimal bound rounds the Hilbert–Schmidt upper estimate upward.

[Koike and Laheurte](https://arxiv.org/abs/2609.35355) determined the transition for fixed times on either side of 2. We use their duality, spectrum and Blaschke-product viewpoint. At the endpoint we retain the cubic term in the product on a tilted contour. The unobserved part of the trace and the terminal field have the *same* limiting kernel after rescaling. This supplies a strict contraction precisely where an estimate with an unspecified time-dependent constant would be insufficient.

## 1. Observation and reflection

By [Koike–Laheurte, Proposition 2.1 and §2.2](https://arxiv.org/pdf/2609.35355), the cost is the best constant in

$$
\|v(2,\cdot)\|_2\le C_\varepsilon(2)\|y\|_{L^2(0,2)},\qquad
v_t=v_x+\varepsilon v_{xx},\quad v|_{x=0,1}=0,\quad y(t)=\varepsilon v_x(t,0).
$$

Take first an arbitrary finite sum
$$
v(t,x)=e^{-x/(2\varepsilon)}
\sum_{n=1}^N a_n e^{-\lambda_nt}\sin(n\pi x),
\quad \lambda_n=\tfrac1{4\varepsilon}+\varepsilon n^2\pi^2.
$$

The trace is $y(t)=\sum b_ne^{-\lambda_nt}$ with $b_n=\varepsilon n\pi a_n$, and its Laplace transform is $Y(z)=\sum b_n/(z+\lambda_n)$. Let $\mathcal E_\varepsilon$ denote the closed span of these exponentials in $L^2(0,\infty)$. Write

$$
H(z)=\frac{\sqrt{1+4\varepsilon z}}{2\varepsilon},\quad
F(z)=\frac{\sinh H(z)}{H(z)},\quad
B(z)=\prod_{n\ge1}\frac{\lambda_n-z}{\lambda_n+z}
=\frac{F(-z)}{F(z)}.
$$

The last equality follows from the [Euler product for $\sinh$](https://dlmf.nist.gov/4.36.E1). The branch of the square root with nonnegative real part is used for estimates. The quotient defining $F$ is entire in $z$ with removable values filled in. The product converges locally uniformly away from its poles since $\sum_n\lambda_n^{-1}<\infty$ at fixed $\varepsilon$.

There is an isometric involution $J_\varepsilon$ of $\mathcal E_\varepsilon$ taking $y$ to $g$ with Laplace transform $G(z)=B(z)Y(-z)$ on the right half-plane, with removable singularities understood. Indeed, truncate the product at $m\ge N$. The poles of $Y(-z)$ cancel and the resulting strictly proper rational function has only simple poles among $-\lambda_1,\ldots,-\lambda_m$. It is the transform of a finite exponential sum. On the imaginary axis these products have modulus one, so Plancherel and dominated convergence give an $L^2$ limit $g$ with $\|g\|_2=\|y\|_2$. Right-half-plane evaluations are continuous by Cauchy–Schwarz. On the boundary the reflection rule $G(iw)=B(iw)Y(-iw)$ extends by continuity to the closed span and squares to the identity because $B(iw)B(-iw)=1$. This proves the assertion, including surjectivity. In particular for the finite sums and $\Re z<0$ off the poles,

$$
Y(z)=B(z)G(-z).
$$

## 2. Two kernels on one contour

Put $s=\varepsilon^{-2/3}$ and use the upward contour
$$
\Gamma:\quad \zeta=-p+ib,\qquad p=\tfrac12+|b|/3,\quad -\infty<b<\infty.
$$
For small $\varepsilon$, $s/2<\lambda_1$. Define
$$
P_x(z)=e^{-x/(2\varepsilon)}\frac{\sinh(xH(z))}{\varepsilon H(z)},\qquad
M_\varepsilon(\zeta)=e^{2s\zeta}B(s\zeta).
$$

The multiplier $P_x$ is entire and $P_x(-\lambda_n)=e^{-x/(2\varepsilon)}\sin(n\pi x)/(\varepsilon n\pi)$. Thus for finite sums

$$
v(2,x)=\frac1{2\pi i}\int_{s\Gamma} e^{2z}P_x(z)Y(z)\,dz,\qquad
y(2+t)=\frac1{2\pi i}\int_{s\Gamma} e^{(2+t)z}Y(z)\,dz,\quad t\ge0.
$$

For either identity close on the left by the vertical segment joining the cut rays. For a fixed finite sum and fixed viscosity, the segment eventually lies left of every pole of $Y$. There $Y(z)=O(1/|z|)$ and $P_x$ grows at most as $C_\varepsilon\exp(C_\varepsilon\sqrt{|z|})$ for $0\le x\le1$. The negative real part on the segment is comparable in magnitude to the cut radius. Its integral tends to zero, and the residues give the two identities. This step precedes the replacement of $Y$ by the infinite-product formula.

Define $D_s f(U)=s^{-1/2}f(U/s)$ on the positive half-line, a unitary dilation, and $q=D_sg$. Then
$G(-s\zeta)=s^{-1/2}\int_0^\infty e^{U\zeta}q(U)\,dU$.
The dilated tail $s^{-1/2}y(2+X/s)$ and the dilated terminal state $s^{-1/2}v(2,X/s)$ extended by zero beyond $s$ are respectively $T_\varepsilon q$ and $S_\varepsilon q$, with kernels

$$
T_\varepsilon(X,U)=\frac1{2\pi i}\int_\Gamma M_\varepsilon(\zeta)e^{(X+U)\zeta}\,d\zeta,
$$
$$
S_\varepsilon(X,U)=\frac{\mathbf1_{0<X<s}}{2\pi i}
\int_\Gamma M_\varepsilon(\zeta)P_{X/s}(s\zeta)e^{U\zeta}\,d\zeta.
$$

The bounds in §3 justify the interchange and define both operators on all of $L^2(0,\infty)$. No restriction on $N$ depends on $\varepsilon$. In this notation

$$
\|v(2)\|_2^2=\|S_\varepsilon q\|_2^2,\qquad
\|y\|_{L^2(0,2)}^2=\|q\|_2^2-\|T_\varepsilon q\|_2^2. \tag{1}
$$

## 3. Uniform control of the whole contour

We prove, with positive constants independent of sufficiently small $\varepsilon$,
$$
|M_\varepsilon(\zeta)|\le C e^{-c|b|},\qquad
|M_\varepsilon(\zeta)P_{X/s}(s\zeta)|\le C e^{-c(|b|+X)}\quad (0<X<s). \tag{2}
$$

Use the dimensionless quantities
$$
R=4\varepsilon sp,\quad W=4\varepsilon s|b|,\quad
A=\Re\sqrt{1+R+iW},\quad D=\Re\sqrt{1-R+iW},\quad
\rho_\pm=\sqrt{(1\pm R)^2+W^2}.
$$
Thus $W\le3R$, and for $|b|\ge3$ we have $W\ge2R$. On $|b|\le3$ we have $R\le6\varepsilon^{1/3}$, so for small viscosity $D^2\ge 1-R\ge1/2$. For $|b|\ge3$, $D^2=(\rho_-+1-R)/2\ge(W+1-R)/2\ge1/2$ as well.

The ratio $|H(s\zeta)/H(-s\zeta)|$ is at most one. Factoring the dominant exponential in each hyperbolic sine and using $D\ge1/\sqrt2$ gives
$$
|M_\varepsilon|\le C e^{\Phi_0},\quad
|M_\varepsilon P_x|\le C e^{(1-x)\Phi_0+x\Phi_1},\qquad
\Phi_0=\frac{A-D-R}{2\varepsilon},\quad
\Phi_1=\frac{A-1-R}{2\varepsilon}.
$$
Indeed $|P_x|\le C\exp(x(D-1)/(2\varepsilon))$, since $|\varepsilon H(s\zeta)|\ge D/2$.

**The endpoint $x=1$.** We have $A\le 1+7R/8$. To see this, $A^2-W^2/(4A^2)=1+R$, with strictly increasing left side as a function of $A>0$. For $a=1+7R/8$,
$$
4a^2(a^2-1-R)\ge3R(1+7R/8)^2\ge(21/2)R^2\ge W^2 .
$$
Consequently $\Phi_1\le-sp/4$.

**The endpoint $x=0$.** On $|b|\le3$ the Taylor expansion of the square roots gives $A-D=R+O((R+W)^3)$ uniformly. The quadratic terms in the real parts agree. Hence $\Phi_0$ is bounded above since $\varepsilon^2s^3=1$.

On $|b|\ge3$, we first show $A+D\ge2$. For $R\le2$, compare $A,D$ with $1+R/2,1-R/2$, respectively. For either positive trial value $a=1\pm R/2$ we have $4a^2(a^2-1\mp R)=a^2R^2\le4R^2\le W^2$. The same increasing-function test gives the lower bounds, with the zero trial value automatic. For $R>2$, $A\ge1$ and $D^2\ge(1+R)/2>1$. Now
$$
A^2-D^2=R+\frac{2R}{\rho_++\rho_-},\qquad
\rho_++\rho_-\ge2\sqrt{1+W^2}
$$
by the triangle inequality. Dividing by $A+D$ gives
$$
\Phi_0\le-sp\left(1-\frac1{\sqrt{1+W^2}}\right)
\le-\tfrac14 sp\min(W^2,1).
$$
For $W\le1$, $spW^2=16p b^2$ by the choice of $s$. For $W\ge1$, $sp\ge p$ when $s\ge1$. Together these imply $\Phi_0\le C-c|b|$ everywhere.

Finally $x\Phi_1\le-Xp/4$ for $x=X/s$. If $x\le1/2$, retain at least half the decay of $\Phi_0$. If $x>1/2$, split $-Xp/4$ into two halves, using $p\ge1/2$ for the $X$ decay and $X>s/2\ge1/2$ for the $|b|$ decay. This proves (2). In particular $|d\zeta/db|$ is bounded away from the single corner and $|e^{U\zeta}|\le e^{-U/2}$. The contour integrals converge absolutely, Fubini applies for $q\in L^2$, and each kernel is dominated by $C e^{-c(X+U)}$.

## 4. The common limit

For fixed $\zeta\in\Gamma$, the Taylor series gives
$$
H(\pm s\zeta)=\frac{1}{2\varepsilon}\pm s\zeta-\varepsilon s^2\zeta^2
\pm2\varepsilon^2s^3\zeta^3+O_\zeta(\varepsilon^3s^4).
$$
Both real parts tend to infinity and $H(s\zeta)/H(-s\zeta)\to1$. Therefore
$$
M_\varepsilon(\zeta)\longrightarrow e^{-4\zeta^3}.
$$
For each fixed $X>0$, set $x=X/s$. We have
$x(H(s\zeta)-1/(2\varepsilon))\to X\zeta$,
$2\varepsilon H(s\zeta)\to1$ and $x\Re H(s\zeta)\to+\infty$. Hence
$P_{X/s}(s\zeta)\to e^{X\zeta}$. This limit need not hold at the spatial boundary $X=0$, a null set. By (2) and dominated convergence, first in $b$ and then in $(X,U)$, both operators converge in Hilbert–Schmidt norm to the operator $K$ with kernel
$$
k(X+U),\qquad k(t)=\frac1{2\pi i}\int_\Gamma e^{t\zeta-4\zeta^3}\,d\zeta .
$$

Set $a=12^{1/3}$. The change $w=-a\zeta$ reverses orientation, canceled by the sign of the differential. The new rays have limiting angles $\pm\arctan(3)$ in the Airy decay sectors. They can be deformed to angles $\pm\pi/3$ by Cauchy's theorem, since the integrand is entire and the connecting arcs have uniform cubic decay. The [Airy integral, DLMF 9.5.4](https://dlmf.nist.gov/9.5.E4) gives
$$
k(t)=a^{-1}\mathrm{Ai}(t/a).
$$
A unitary change of length scale now gives $\|K\|_{\rm op}=h$.

## 5. A strict contraction and all initial data

Put $f=\mathrm{Ai}$, $I=\int_0^\infty t f(t)^2\,dt$ and $J=\int_0^\infty f'(t)^2\,dt$. The contour representation above and its differentiated form give exponential decay at $+\infty$. Integrating $f''=tf$ against $f$ and $tf'$ yields
$$
I=-f(0)f'(0)-J,\qquad -J/2=-I.
$$
Using the [value at zero](https://dlmf.nist.gov/9.2.E3), [derivative at zero](https://dlmf.nist.gov/9.2.E4) and the [gamma reflection formula](https://dlmf.nist.gov/5.5.E3), we conclude
$$
h^2\le\|\mathcal A\|_{\rm HS}^2
=\int_0^\infty t\mathrm{Ai}(t)^2\,dt
=-f(0)f'(0)/3=\frac1{6\pi\sqrt3}<1. \tag{3}
$$

In fact only strict contraction is needed. A check independent of the special-function values follows by deforming $\Gamma$ to $\Re\zeta=-1/2$. At height $|b|$ the horizontal connector has real exponent $-pt+4p^3-12pb^2$ for $1/2\le p\le1/2+|b|/3$, tending uniformly to $-\infty$ at least quadratically as $|b|\to\infty$ for $t\ge0$. The Gaussian integral gives $|k(t)|\le e^{(1-t)/2}/(2\sqrt{6\pi})$ and thus $\|K\|_{\rm HS}^2\le e/(24\pi)<1$.

By §4, $\|T_\varepsilon\|_{\rm op}\to h$ and $\|S_\varepsilon\|_{\rm op}\to h$. For all sufficiently small $\varepsilon$, (1) gives an observability constant for **every** finite sum bounded by
$$
\frac{\|S_\varepsilon\|_{\rm op}}{\sqrt{1-\|T_\varepsilon\|_{\rm op}^2}} .
$$

At each such fixed $\varepsilon$, multiplication by $e^{x/(2\varepsilon)}$ preserves $H^2\cap H^1_0$. Approximate this weighted initial datum by its Fourier sine partial sums in that space and undo the weight. The sine series evolution is contractive in the Dirichlet Laplacian graph norm because its coefficients acquire factors $e^{-\lambda_nt}$. After undoing the weight, convergence is therefore uniform in time on $[0,2]$ in $H^2$ for fixed viscosity. The spatial derivative trace at zero is continuous in this norm. Both sides of the observability inequality pass to the limit with the same constant. No uniformity in the approximation rate across viscosities is needed. By the duality stated in §1 this proves
$$
\limsup_{\varepsilon\downarrow0} C_\varepsilon(2)\le h/\sqrt{1-h^2}.
$$

## 6. Matching lower bound

The remaining question is which inputs $q$ in (1) can be tested. For fixed small viscosity, their closure is $\mathcal M_\varepsilon=D_s\mathcal E_\varepsilon$, by the surjectivity in §1. The denominator in (1) is bounded away from zero on the unit sphere, so the ratio there has the same supremum over this closure as over the finite-sum inputs.

Let $\Pi_\varepsilon$ be the orthogonal projection onto $\mathcal M_\varepsilon$. For every fixed $a>0$, the distance from $e^{-a U}$ to this space is
$$
\|(1-\Pi_\varepsilon)e^{-a U}\|_2^2
=\frac{1}{2a}\prod_{n\ge1}
\left|\frac{\lambda_n/s-a}{\lambda_n/s+a}\right|^2
=\frac{|B(sa)|^2}{2a}.
$$
Indeed, for the first $m$ exponentials of rates $\mu_j=\lambda_j/s$, the squared distance equals the Gram determinant after adjoining rate $a$ divided by the original Gram determinant. Apply the Cauchy identity
$\det[1/(\mu_i+\mu_j)]=\prod_{i<j}(\mu_i-\mu_j)^2/\prod_{i,j}(\mu_i+\mu_j)$
and let $m$ increase. A coincident rate gives zero directly.

For small viscosity $sa<\lambda_1$, and the square-root expansion of §4 at the fixed positive argument $a$ gives $\log|B(sa)|=-2sa-4a^3+o(1)$. Hence the distances tend to zero. The test exponentials span a dense subspace, since a function orthogonal to all has Laplace transform zero on the positive real axis, hence zero on the right half-plane and is zero by Fourier uniqueness. It follows that $\Pi_\varepsilon\to I$ strongly.

Take any unit vector $q$ and normalize $\Pi_\varepsilon q$ for small viscosity. These admissible vectors converge to $q$. Operator-norm convergence in §4 and (1) give
$$
\liminf_{\varepsilon\downarrow0} C_\varepsilon(2)
\ge \frac{\|Kq\|_2}{\sqrt{1-\|Kq\|_2^2}}.
$$
Taking the supremum proves the limit formula. Since $\mathrm{Ai}(0)>0$, $K$ is nonzero. All kernels preserve real functions, so the same constants apply to real data.

## Attribution and verification

The question was proposed by [Jiachen Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/689). The starting observability formulation, spectral data and Blaschke-product method come from [Kai Koike and Vincent Laheurte](https://arxiv.org/abs/2609.35355), especially §§2, 3 and 6–7. The Airy formulas are from the NIST DLMF as linked above. The asserted endpoint argument is offered for independent mathematical review. OpenAI Codex (GPT-6) assisted in derivation, writing and computational checks. The accompanying checks are not part of the proof.
