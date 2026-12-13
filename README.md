# PC-90032 · The endpoint at two transit times

[Maksim Krutikov](https://orcid.org/0009-0004-2011-6630) · Independent researcher · ORCID 0009-0004-2011-6630 · [maxkrut](https://github.com/maxkrut)

Proposed complete answer to [Jiachen Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/689). Status is **awaiting independent mathematical review**. Read the [proof](submission/proof.md) first.

The claimed limit of the optimal control cost at $T=2$ is $h/\sqrt{1-h^2}$, where $h$ is the operator norm of the integral operator with kernel $\mathrm{Ai}(X+U)$ on the positive half-line. The resulting upper estimate is $1/\sqrt{6\pi\sqrt 3-1}<0.178$. The requested boundedness follows by §5 without the matching lower-bound argument in §6.

The approach builds on [Koike and Laheurte](https://arxiv.org/abs/2609.35355). Dilation by $\varepsilon^{-2/3}$ retains the cubic term of the reflected Blaschke product. A single tilted contour controls both the unobserved part of the trace and the terminal field, uniformly in the number of modes. Both kernels converge in Hilbert–Schmidt norm. The proof gives a separate Gaussian contraction bound without using the special-function values.

## Reproducible checks

Run the following command here with standard Python 3.10+ and no packages.

~~~sh
python -I -B check.py
~~~

[Recorded output](check_output.txt) · [Work log](log.md) · [Selected computation events](trace/events.jsonl)

The script checks 12 finite projection identities over rational numbers and the cubic Taylor coefficient. It compares two computations of the kernel action on $q(U)=e^{-U}$. This is an operator probe on the half-line. The proof separately handles admissibility by projection. For $s=\varepsilon^{-2/3}$ the scaled Laplace factor of this probe is $1/(1-\zeta)$. One implementation integrates on the tilted contour. The other sums residues at $\zeta=-\lambda_n/s$ with 105-digit decimal working precision, using
$$
\operatorname{Res}_{z=-\lambda_n} B(z)=
(-1)^{n+1}2\varepsilon(n\pi)^2F(\lambda_n).
$$
For each of three viscosities and four positive spatial arguments it checks both kernels. These are diagnostics, with no rigorous numerical error bound. Neither the finite tests nor the sampled convergence replace the all-frequency estimates in the proof.

AI assistance by OpenAI Codex (GPT-6). The linked proof names the original sources and records the scope of the argument.
