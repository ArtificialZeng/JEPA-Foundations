# Identifiability and infinite gauge ambiguity in joint-embedding predictive world models

**Status:** independent-research candidate, 2026-12-25. This is a population mathematical result in a specified family, not a landmark claim, accepted paper, or a full theory of all JEPA architectures. The draft must be independently reviewed before submission.

## Main results

- For stationary isotropic Gaussian worlds with a hidden random scalar persistence R in [-1,1], shared-encoder JEPA with exact Gaussian embedding marginals and arbitrary squared-error predictors has a sharp global optimality boundary: linear coordinates minimize if and only if |E R| >= E R^2. The strict failure side is established using a complete smooth Gaussian-preserving quadratic flow, not an unconstrained eigenfunction.
- At equality, there is exact rigidity if the mixing distribution has interior mass, and total non-identifiability for endpoint/reset mixtures.
- A controlled Gaussian reset process has countably many mutually linearly orthogonal, smooth, invertible and observationally equivalent coordinate systems. For any finite-dimensional feature representation, worst-case population linear readout R² is zero.
- Even finite exact point-label anchors do not eliminate the worst-case linear-readout ambiguity without a uniform gauge complexity bound.
- Smooth-density approximations preserve the linear dynamics and yield arbitrarily near-optimal zero-linear-readout gauges even though exact optima are linear.

See the PDF and TeX for hypotheses, full proofs, precise scope and references. In particular, nonlinear ICA nonidentifiability, Gaussian-preserving flows and classical Lancaster/Hermite spectra are prior art. No exhaustive novelty claim is made. The extended search surfaced a particularly close ICLR 2027 submission on temporal action structure and spectral phase transitions; its exact primary-text overlap is unresolved (see novelty_audit.md).

## Files
- manuscript.pdf: paper draft.
- manuscript.tex: LaTeX source.
- verify.py: deterministic quadrature checks of the quadratic flow and gauge orthogonality.
- phase_checks.csv, gauge_R2.csv, verification.txt: generated numerical outputs.
- phase_gauge.pdf, phase_gauge.png: vector and raster figure.
- requirements.txt: versions used for current verification (compatible recent versions can also be used).

## Reproduce

Python 3 with numpy, scipy, matplotlib installed:

    python verify.py
    pdflatex manuscript.tex
    pdflatex manuscript.tex

No external data, GPU or remote APIs required. The verification evaluates the conditional-mean objective directly, not a trained JEPA. Numerical comparisons are not interval-arithmetic certificates. The proofs are the primary result.

## Pre-publication work

1. Ask an independent specialist to check every proof and the distinction between exact Gaussian regularization and practicable approximate penalties.
2. Extend the prior-art search to full manuscripts on operator spectra, nonlinear ICA and statistical identifiability under controlled dynamics.
3. Train finite-capacity encoders near the phase boundary, compare anti-collapse constraints, and test intervention families that break the gauge symmetry.
4. Only then judge scope and venue fit.
