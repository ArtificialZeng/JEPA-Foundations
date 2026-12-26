# JEPA mathematical limits, fourth-stage research note

This standalone note complements the 26-page third stage. It focuses on finite-batch Gaussian regularization and batch-dependent encoders.
- manuscript.pdf and manuscript.tex: 12-page paper, 13 numbered results, proofs and references.
- novelty_audit.md and proof_audit.md: source and proof scope checks.
- verify.py: independent exact/rational and float64 numerical tests.
- verification.txt: run results; gaussian_gap.csv, batch_checks.pdf and PNG: figure data and figure.
- 研究结论.md: Chinese summary and limits.
- SHA256SUMS: file integrity.

Run: Python 3.11+ with NumPy, SciPy, Matplotlib (requirements.txt). Execute from this directory: `python verify.py`. A regular TeX Live LaTeX installation builds manuscript.tex with pdflatex twice. The included numerical data use the official-style scalar 17-knot quadrature. No external data or neural optimizer training is needed.

This is a research manuscript draft, not a verified historical breakthrough. It has not been submitted to a venue.
