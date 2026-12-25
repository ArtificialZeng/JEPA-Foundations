# JEPA Foundations

Mathematical research on Joint-Embedding Predictive Architectures (JEPAs) and predictive world models, including identifiability, coordinate ambiguity, and conditions for recovery.

[简体中文](README.zh-CN.md)

> **Research status:** AI-assisted research drafts, with analytical proofs and reproducible synthetic checks under explicitly stated assumptions. They are not peer-reviewed, do not claim historical priority, and do not establish the success or failure of every JEPA architecture.

## Research manuscripts

| Study | Manuscript and related files |
| --- | --- |
| **Identifiability and Infinite Gauge Ambiguity in Joint-Embedding Predictive World Models** | [Paper (PDF)](studies/JEPAPhase/manuscript.pdf) · [LaTeX](studies/JEPAPhase/manuscript.tex) · [Study & reproducibility](studies/JEPAPhase/README.md) · [Preliminary novelty audit](studies/JEPAPhase/novelty_audit.md) |
| **The Compactness Boundary of Predictive World Models** | [Paper (PDF)](studies/JEPAPhase2/extension.pdf) · [LaTeX](studies/JEPAPhase2/extension.tex) · [Study & reproducibility](studies/JEPAPhase2/README.md) · [Second-pass review and priority audit](studies/JEPAPhase2/review_audit.md) |

### Selected mathematical results

- A necessary-and-sufficient criterion for linear population-optimality in a particular Gaussian random-persistence model, under an exact Gaussian marginal constraint and unrestricted squared-error predictors.
- An infinite family of observationally indistinguishable, mutually linearly orthogonal Gaussian coordinate systems in a controlled reset world.
- An essential-spectrum boundary for universal finite-dimensional linear readout of whitened predictive frames, with explicit capacity bounds for compact transition operators.
- Compact controlled-action certificates giving a common finite dictionary under given calibrated conditional-mean relations; an exact smooth transition-kernel ambiguity example, and a sharp minimax anchor reconstruction risk within a specific bounded planar gauge class.

These results distinguish predictability from identifiability. The negative results have precisely delimited assumptions. They are not universal impossibility theorems for all learned world models, nor demonstrations of practical neural training performance.

## Reproduce the checks

Both studies include their own Python script, CSV outputs, verification logs, figures, dependencies, and SHA-256 integrity manifest. No external data or GPU is required.

```bash
cd studies/JEPAPhase
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python verify.py
```

```bash
cd studies/JEPAPhase2
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python verify_extension.py
```

Run the checksum commands before regenerating outputs: generated figures may differ in file metadata across software environments. The scripts provide numerical consistency checks of the explicit constructions, not machine-checked formal proofs.

## Open scientific questions

- Independently review all proof steps and reconcile the initial phase criterion with the closest earlier work.
- Compare the full text of the ICLR 2027 manuscript on temporal action structure and predictive-state identifiability; access was blocked by browser verification at preparation time.
- Generalize beyond the specified population, exact whitening/Gaussianity, stationary kernels, and calibrated action models; investigate finite samples, approximation, and neural learning.
- Establish empirical relevance on real-world problems before making broader claims.
