# Identical Predictive Landscapes, Different Information Capacities

Stage VII — public review candidate, 26 December 2026.

The central result is a sharp separation of complete affine loss landscapes from the noisy task-information frontier. A Gaussian OU model and a standardized Poisson immigration–death model have exactly the same product eigenbasis eigenvalues and are unitarily equivalent as conditional-prediction operators. The equivalence carries every white encoder frame to another frame with the same optimized affine loss, at all noise strengths, yet their asymptotic task-information capacity coefficients differ.

See manuscript.pdf / manuscript.tex, proof_audit.md, novelty_audit.md and 研究结论.md. The study is population mathematical theory with numerical supporting checks, not formal proof or neural training.

## Reproduce
Python 3.12 tested with NumPy 2.3.5, SciPy 1.17.0, matplotlib. Run:
  python verify.py
  pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
  pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex

verify.py produces the analytic and numeric geometry plot and atomic_linear_curves.csv. The 1595 deterministic checks reported in verification.txt are selected finite quadrature, matrix and explicit-code computations; they are not a replacement for the analytic arguments or independent review. SHA256SUMS checks the delivered files. Published as an AI-assisted research draft for independent mathematical review.
