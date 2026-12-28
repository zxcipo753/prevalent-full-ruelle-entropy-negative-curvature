# Full Ruelle entropy and prevalent quantum unique ergodicity in negative curvature

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Results

Fix a closed connected smooth manifold of dimension $d\ge 2$ admitting strict negative sectional curvature. Write $G^t$ for unit-speed geodesic flow and $D_\mu$ for the mean sum of its positive Lyapunov exponents, with multiplicities. Entropy is for $G^1$ with natural logarithms.

Theorem 1 gives one Haar-null Borel exceptional set of smooth strictly negatively curved metrics. For any metric outside it, every semiclassical measure of normalized states satisfying

$$
\|(-h^2\Delta_g-1)u_h\|_2=o(h/|\log h|)
$$

satisfies $h_{\mathrm{KS}}(\mu)=D_\mu$ and equals normalized Liouville measure. This includes all normalized Laplace eigenfunctions at their eigenfrequencies. The preimage of the same exceptional set in logarithmic conformal coordinates is Haar-null in every conformal class. The probe is a single compactly supported law giving probability zero to each fixed translate of the exceptional set.

Corollary 2 and Theorem 8 give simultaneous conclusions for nonzero perturbations in a dense real linear space through any prescribed base metric and for moving families satisfying (32). Full entropy at an arbitrary prescribed metric remains open. Proposition 7 proves the half bound there and gives a sufficient condition for a stronger bound.

Theorem 9 quantifies the entropy loss for finite logarithmically rescaled residuals. Condition (35) gives $h_{\mathrm{KS}}(\mu)\ge 5D_\mu/8$. Proposition 10 constructs states with positive mass on a closed orbit in hard spectral windows of any fixed positive logarithmic width.

## Reading the argument

- Sections 2 and 3 establish fixed-endpoint derivative bounds and the weighted kernel expansion.
- Sections 4 through 6 count nearby traces, separate the remaining pairs and take the supremum over whole frequency intervals before removing the exceptional set.
- Sections 7 and 8 convert the kernel estimate to entropy and identify the cancellation needed at a prescribed metric.
- Sections 9 through 11 treat moving metrics, positive widths and scarring.

The [Anosov half-entropy paper](https://doi.org/10.5281/zenodo.25690664) is cited for comparison. The argument here derives the kernel and entropy estimates it uses.

## Reproduction

Run these commands in this directory with Tectonic and Python 3.8 or later.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography is in the LaTeX source. The script uses only the Python standard library. A successful run reports 24,100 finite checks in 26 groups.

The checks cover finite algebraic identities, symbolic examples and sample exponent budgets. In the second phase transport check the shape value is independent of the radius defining the speed. That check tests formal cancellation. The radial product test separately uses consistent hyperbolic radii. The symbolic block model assumes the fragments are available. The geometric counting, uniform analytic estimates, probability-one statement and limiting entropy argument are proved in the paper.

To verify the distributed files before rebuilding, run the following command.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The manifest covers the other six files, including the hidden Zenodo metadata file. Recompiling can change PDF timestamps and hence the digest.
