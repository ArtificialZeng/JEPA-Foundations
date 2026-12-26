# The Mathematical Limits of Joint-Embedding Predictive Architectures

Research draft, 26 December 2026. **Not peer-reviewed; not claimed to be a landmark, universal JEPA verdict, or a formally verified Lean proof.**

## Central results

- Theorem 2: exact lower-semicontinuous envelope of optimized nonlinear-head predictive loss, including fixed atomless marginal laws and continuous penalties. Chen's prior single-kernel whitened result B5.2 is explicitly credited.
- Theorems 5–7: characterize exactly attained optimizer partitions and separate actual state collisions from arbitrarily small separation. These have different sharp spectral thresholds.
- Theorems 9–10: computable spectral signature-margin conditions that are necessary and sufficient for uniform squared-task and achievable policy-regret calibration over all nearly optimal encoder/channel pairs in the finite stationary model.
- Theorems 11–14: every globally optimal unrestricted-head code in a complete permutation-control family is injective, yet the worst small-noise goal success is exactly (d+1)/n. Channel-matched training and uniform Lipschitz heads supply quantitative repairs in that model.
- Theorem 15: exact optimum and all-minimizer classification for affine action-dependent heads for arbitrary finite group action on a finite state space; the integer irreducible dimensions determine the zero-loss capacity boundary.
- Theorems 17–19: hard Gaussianity, all deterministic task permutations/horizons, and even any continuous law-only soft penalty do not give a uniform noisy-control guarantee for unrestricted predictive heads. Training with noise can still fail when signature excitation is absent.

The model is precise: stationary common-marginal kernels and shared-encoder squared prediction (or the explicitly stated affine, symmetric-alignment or separate-encoder variants), full observable finite states for the policy criterion, arbitrary measurable heads unless otherwise stated. Theorems do not necessarily apply to stop-gradient/EMA dynamics, real image backbones, finite stochastic optimization, batch-coupled encoders, or arbitrary nonstationary/partially observed control.

## Files
- manuscript.pdf: full analytic proof manuscript.
- manuscript.tex: LaTeX source.
- verify.py: deterministic synthetic checks.
- exact_certificates.py: small exact rational algebra certificates (not Lean).
- *_noise.csv, nonattainment.csv, gaussian_noisy_training.csv; limits_checks.pdf/png: numerical tables and panel figure.
- verification.txt, exact_verification.txt: observed verification outputs.
- novelty_audit.md: source comparisons, including explicitly conceded overlaps.
- proof_audit.md: dependency and assumption review.

## Reproduce

Tested with Python, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, SymPy 1.14.0.
Run checksum validation before regenerating outputs, because PDF metadata and rendering can vary.

```bash
sha256sum -c SHA256SUMS
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verify.py
python exact_certificates.py
# LaTeX toolchain with amsmath, amssymb, amsthm, geometry, graphicx, hyperref, microtype:
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

All proofs are analytic. The scripts verify selected constructions and numerical identities, not the general quantified theorems. No data downloads or GPU required.
