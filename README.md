# Full Ruelle entropy and prevalent quantum unique ergodicity in negative curvature

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised manuscript](main.tex) · [Source bundle](source.tar.gz) · [Finite checks](verify.py) · [First-release citation](CITATION.cff)

**Version note.** The [PDF](main.pdf) is the [first release](https://doi.org/10.5281/zenodo.25721601). The revised source retains the first-release date. It adds simultaneous avoidance of the exceptional set, the spectral-law theorem, the optimized filter lower bound and the cubic expansion in a hard window. These additions are in the source only. The bundle contains the revised LaTeX file, its companion program and checksums for those two files.

## The exceptional set

Fix a closed connected smooth manifold of dimension $d\ge 2$ admitting strictly negative sectional curvature. Write $D_\mu$ for the mean sum of the positive Lyapunov exponents of the unit-speed geodesic flow, with multiplicities. Entropy is for the time-one map with natural logarithms.

Theorem 1 gives a single Haar-null Borel set $E$ of smooth strictly negatively curved metrics. For each such metric outside $E$, every semiclassical limit of normalized states with

$$
\|(-h^2\Delta_g-1)u_h\|_2=o(h/|\log h|)
$$

satisfies $h_{\mathrm{KS}}(\mu)=D_\mu$ and equals Liouville probability. This includes all normalized Laplace eigenfunctions at their eigenfrequencies. The preimage of the same set in logarithmic conformal coordinates is Haar-null in every conformal class. A single compactly supported law gives probability zero to each fixed translate.

Corollary 2 gives a dense real linear space of perturbations through any prescribed base, with simultaneous avoidance of $E$ for every nonzero perturbation preserving negative curvature. Theorem 8 also treats moving families with amplitude at least $h^\alpha$ for fixed $0\le\alpha<1$ and smooth convergence to a negatively curved metric. At a prescribed center Proposition 7 gives the half bound and a criterion for improving it. Full entropy at the center does not follow.

## What the spectral distribution controls

Let $n=d-1$, $H=-h^2\Delta_g$ and $L=|\log h|$. Under Theorem 9, suppose the spectral laws of $L(H-1)/(2h)$ converge to a probability $w(x)\,dx+\omega_s$ along the sequence defining $\mu$. Then $\mu$ dominates Liouville probability times the singular mass, and

$$
D_\mu-h_{\mathrm{KS}}(\mu)\le\frac{n}{2\pi}\left(\int_{\mathbb R}\sqrt{w(x)}\,dx\right)^2.
$$

A norm residual at most $ch/L$ gives a deficit at most $nc/2$. Hard spectral support in $|H-1|\le ch/L$ gives $nc/(2\pi)$. The distinction affects concentration on an oriented periodic orbit.

Proposition 10 gives positive mass at every $c>0$ for every negatively curved metric. For a surface metric outside $E$ and a fixed orbit of positive exponent $\chi$, Theorem 11 gives the maximal limiting mass in a hard window as $c\downarrow0$,

$$
\frac{c}{2\pi\chi}-\frac{c^3}{288\pi\chi^3}+O(c^4).
$$

For a metric outside $E$ the same expansion holds in higher dimensions if all positive exponents on the orbit equal $\chi$. The general bound in Theorem 11 applies to the entropy deficit capped separately on each ergodic component.

## Reading the argument

- Sections 2–6 derive the weighted kernel expansion and bound its moments by counting covered tuples of geodesics and separating the other tuples by a local metric variation.
- Sections 7–9 pass from a squared kernel estimate to entropy and treat prescribed and moving metrics.
- Section 10 turns the entropy deficit into a positive quadratic form on spectral filters. Sections 11–12 compare time concentration with a resolvent estimate that retains the phase.

The [Anosov half-entropy paper](https://doi.org/10.5281/zenodo.25690664) treats every fixed closed Anosov metric. The [companion paper on Anosov flows and scarring](https://github.com/zxcipo753/prevalent-full-ruelle-entropy-anosov-flows-cusps-and-scar-curve/releases/tag/v1.0.0) gives a broader prevalence theorem and a sharp norm-residual curve in the equal-exponent case. The present source develops the estimates it uses and distinguishes a hard cutoff from a norm constraint.

## Reproduction

Verify the distributed files before rebuilding. The manifest includes the hidden Zenodo metadata. The bibliography is part of the source.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The Python program uses only the standard library (Python 3.8 or later). A successful run reports 44,694 checks in 39 groups. These are finite identities and examples. The phase transport test uses an independent shape variable. The radial product test uses consistent hyperbolic radii. The block model assumes the fragments are available. The geometry, operator bounds, probability-one statements and limiting arguments are proved analytically.

To typeset the revised source separately with Tectonic, use a fresh output directory so the first-release PDF is preserved.

~~~sh
mkdir -p build
tectonic --outdir build main.tex
~~~
