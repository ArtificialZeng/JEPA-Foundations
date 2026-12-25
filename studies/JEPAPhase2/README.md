# The Compactness Boundary of Predictive World Models
Second-pass mathematical extension to **Identifiability and Infinite Gauge Ambiguity in Joint-Embedding Predictive World Models** (first 11-page draft). This is a private research candidate, not an accepted or independently referee-verified paper.

- extension.pdf: 11-page mathematical manuscript.
- extension.tex: complete LaTeX source.
- verify_extension.py: deterministic quadrature and finite operator/example tests.
- anchor_checks.csv, essential_boundary.csv, verification.txt: outputs.
- extension_checks.pdf/png: figure.
- review_audit.md: scope, proof review and closest-prior-art audit.
- SHA256SUMS: integrity manifest.

## Reproduce

Python 3 with numpy, scipy, matplotlib. Tested versions as in requirements.txt.

    python verify_extension.py
    pdflatex extension.tex
    pdflatex extension.tex

The proof is the primary contribution. No real data, GPU, external API, or learned model is needed for the checks. The code verifies explicit constructions and formulas rather than certifying every theorem by a proof assistant.

## Key contributions

An exact essential-spectrum boundary for finite dictionaries over the whitened predictive-frame class; an exact compact-operator capacity bound; compact action-word and stacked-matrix certificates for common linear recovery; smooth, action-dependent exact gauge ambiguity with unpredictable coordinates; rotation-reset gauge classification and a single calibrated intervention breaking it; and a closed-form deterministic minimax anchor reconstruction risk under bounded phase complexity.
