# The Endogenous-Target Identification Barrier

Study IX — public research draft, 26 December 2026.

**Question:** Does an arbitrarily powerful predictive learner, optimizing even the complete family of latent trajectory laws under interventions, necessarily identify the information needed to predict the raw future and control? No in a shift-closed fully observed controlled innovation world. The study establishes exact whole-law delayed-code equivalence; finite-window, finite saturated bottleneck and continuous rigidity variants; a precise fixed-target mean/distribution and fixed-world/uniform-world distinction; low-dimensional anchors and uniform control certificates; and a sharp task-specific comparison calibration.

See manuscript.pdf, manuscript.tex, proof_audit.md, novelty_audit.md and the Chinese summary. The results have explicit assumptions, are AI-assisted, and await independent review.

Reproduction from this directory:

    sha256sum -c SHA256SUMS
    python -m pip install -r requirements.txt
    python verify.py
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex

The supporting verifier uses exact rational finite path enumeration plus deterministic numerical algebra, sketches, model-based control comparisons and geometric equality witnesses. 5,533 assertions pass, including 612 exact rational checks. No external data, GPU, neural training or formal certification.
