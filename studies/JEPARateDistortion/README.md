# The Price of Decision Information in Joint-Embedding Predictive Architectures

Fifth-stage theoretical research note. It proposes a full analytic resolution of Chen's published OP2 (Open172.JointPrice), derives its sharp leading constant and proves a broader decision rate-distortion law with a factor-of-two distinction between affine and unrestricted clean prediction heads.

**Research status:** independent proof and priority review still required; no claim of S-level historical impact or formal Lean verification.

## Files
- manuscript.pdf / manuscript.tex: full proof and references.
- novelty_audit.md: prior-work/priority comparison.
- proof_audit.md: detailed proof-assumption and quantifier audit.
- verify.py / verification.txt: numerical sub-lemma and feasible scalar-code checks.
- gaussian_price.csv, scalar_modulo.csv, price_checks.pdf/png: figure data and figure.
- 研究结论.md: Chinese technical conclusions and limitations.

Reproduce from this directory:

    sha256sum -c SHA256SUMS
    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=1 python verify.py
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex

The script verifies selected identities, not the general analytically proved statements. No external data or GPU is needed. The analytic achievability uses the classical existence of quantization-good lattices, not a simulated large-dimensional capacity-achieving run.
