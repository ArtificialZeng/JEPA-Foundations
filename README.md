# JEPA Foundations

Mathematical research on Joint-Embedding Predictive Architectures (JEPAs) and predictive world models: identifiability, coordinate ambiguity, optimizer structure, decision sufficiency, and the mathematical limits of actual training objectives.

[简体中文](README.zh-CN.md)

> **Research status:** AI-assisted research drafts, with analytical proofs and reproducible synthetic checks under explicitly stated assumptions. They are not peer-reviewed, do not claim historical priority, and do not establish the success or failure of every JEPA architecture.

## Research manuscripts (ranked by provisional importance and level)

Ranked by provisional scientific importance and level, with the most foundational result first within a tied level. Stage numbers retain the original research chronology. VII ranks first because it establishes that even the complete affine prediction-loss landscape cannot determine robust task-information capacity.

| Study | Manuscript and related files | Main research question and results | Provisional level |
| --- | --- | --- | --- |
| **VII. Identical Predictive Landscapes, Different Information Capacities** | [Paper (PDF)](studies/JEPAUniversality/manuscript.pdf) · [LaTeX](studies/JEPAUniversality/manuscript.tex) · [Study & reproducibility](studies/JEPAUniversality/README.md) · [Novelty audit](studies/JEPAUniversality/novelty_audit.md) · [Proof audit](studies/JEPAUniversality/proof_audit.md) | Can the entire affine prediction-loss landscape determine robust task information? Identically isospectral Gaussian and Poisson worlds have unitarily equivalent white affine losses but distinct exact noisy-information frontiers; establishes a strongly log-concave continuous-host universality class, lattice-host linear achievability, a nonexpansive-encoder separation, and sharp readout-resolution exponent. | **A+ / S-level research candidate** |
| **VI. The Information Capacity of Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPACapacity/manuscript.pdf) · [LaTeX](studies/JEPACapacity/manuscript.tex) · [Study & reproducibility](studies/JEPACapacity/README.md) · [Novelty audit](studies/JEPACapacity/novelty_audit.md) · [Proof audit](studies/JEPACapacity/proof_audit.md) | What is the exact information capacity of a near-optimal multi-context JEPA objective? A sharp loss-budget capacity law for stationary product worlds, nonreversible open-loop action kernels and four prediction-head classes; a fraction-of-tasks price, a matched-noise information cost, and a nonexpansive whitened Gaussian encoder rigidity boundary. | **A+ / S-level research candidate** |
| **V. The Price of Decision Information in Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPARateDistortion/manuscript.pdf) · [LaTeX](studies/JEPARateDistortion/manuscript.tex) · [Study & reproducibility](studies/JEPARateDistortion/README.md) · [Novelty audit](studies/JEPARateDistortion/novelty_audit.md) · [Proof audit](studies/JEPARateDistortion/proof_audit.md) | What is the exact excess prediction cost of preserving a specified decision risk through noise? Proposed analytic resolution of Chen’s OP2 (JointPrice), sharp joint width/noise rate–distortion constants, a factor-of-two split between affine and clean unrestricted heads, and a matching constructive encoder. | **A+ candidate** |
| **IV. The Mathematical Limits of Joint-Embedding Predictive Architectures IV: The Batch-Coupling Boundary** | [Paper (PDF)](studies/JEPABatchBoundary/manuscript.pdf) · [LaTeX](studies/JEPABatchBoundary/manuscript.tex) · [Study & reproducibility](studies/JEPABatchBoundary/README.md) · [Novelty audit](studies/JEPABatchBoundary/novelty_audit.md) · [Proof audit](studies/JEPABatchBoundary/proof_audit.md) | What changes when the training projector depends on the entire batch? Complete finite-codebook pooled optimizer and decision tests; pointwise versus batch-coupled Gaussian penalty limits; explicit two-BatchNorm rank construction and independent-companion diagnostic. | **A− / A candidate** |
| **III. The Mathematical Limits of Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPALimitsV3/manuscript.pdf) · [LaTeX](studies/JEPALimitsV3/manuscript.tex) · [Study & reproducibility](studies/JEPALimitsV3/README.md) · [Novelty audit](studies/JEPALimitsV3/novelty_audit.md) · [Proof audit](studies/JEPALimitsV3/proof_audit.md) | What does the learned-target JEPA objective enforce about task and decision sufficiency? Exact optimizer partitions, sharp collision versus near-collision thresholds, all-near-optima decision calibration, finite-group head capacity, and sharp noise/control separations under stated models. | **A− / A candidate** |
| **II. The Compactness Boundary of Predictive World Models** | [Paper (PDF)](studies/JEPAPhase2/extension.pdf) · [LaTeX](studies/JEPAPhase2/extension.tex) · [Study & reproducibility](studies/JEPAPhase2/README.md) · [Second-pass review and priority audit](studies/JEPAPhase2/review_audit.md) | When can a finite-dimensional linear dictionary recover all admissible predictive representations? Essential-spectrum and compactness boundaries, shared-action recovery certificates, smooth coordinate ambiguity, and a sharp minimax anchor risk for a specified gauge class. | **B+** |
| **I. Identifiability and Infinite Gauge Ambiguity in Joint-Embedding Predictive World Models** | [Paper (PDF)](studies/JEPAPhase/manuscript.pdf) · [LaTeX](studies/JEPAPhase/manuscript.tex) · [Study & reproducibility](studies/JEPAPhase/README.md) · [Preliminary novelty audit](studies/JEPAPhase/novelty_audit.md) | When is a linear representation globally optimal, and can prediction identify physical coordinates? An exact condition in a Gaussian persistence model and infinitely many observationally indistinguishable, mutually linearly orthogonal Gaussian coordinate systems. | **B+** |

**Level convention:** The levels are provisional internal research assessments, not peer-review verdicts, venue predictions, or measured impact. B+ indicates a valuable theoretical contribution with restricted scope and unresolved novelty checks. A− / A candidate indicates a broader foundational claim with substantial analytic support that still needs independent proof, priority, and empirical review. A+ candidate denotes a proposed solution to a substantive open mathematical question or a broader sharp theorem. A+ / S-level research candidate identifies the strongest direction for foundational impact, not an awarded S-level grade. None of the seven studies is certified as an S-level historical breakthrough.

## Selected mathematical results

- Exact isospectral Gaussian/Poisson separation: the entire white affine prediction-loss landscape can be equivalent while noisy task-information frontiers differ; non-Gaussian continuous universality, atomic linear achievability, and encoder/readout regularity boundaries under stated assumptions.
- Exact multi-context information capacity in stationary product worlds, including nonreversible open-loop kernels and clean or deployment-matched noisy training heads; a sharp decision-fraction price, high-frequency necessity, and a separate nonexpansive Gaussian architecture boundary.
- Proposed resolution of Chen’s public JointPrice conjecture (OP2), determining its joint width/noise limit and generalizing it to bounded decision losses and two head classes with a sharp factor-of-two separation.

- An exact linear population-optimality criterion in a particular Gaussian persistence model, and infinitely many coordinate systems indistinguishable by observational prediction.
- An essential-spectrum boundary for universal finite-dimensional readout of whitened predictive frames, with explicit compact-operator capacity bounds and controlled-action recovery certificates.
- Sharp spectral thresholds distinguishing actual information loss, arbitrarily weak separation, linear decoding, and coordinate nonidentifiability. Under specified finite stationary models, necessary-and-sufficient criteria link near-optimal learned signatures to decision regret; finite group actions yield an exact affine-predictor capacity boundary.
- A finite multiset-type characterization of pooled batch-dependent global optima and decision sufficiency; in the fixed-dimensional Gaussian characteristic-function objective, pointwise and batch-dependent encoders have different scaled asymptotic optima. An explicit two-BN topology demonstrates loss-facing projection failure in a specified finite shuffled dataset, not failure of the frozen evaluation backbone.

The studies are complementary. Parts III–VII explicitly distinguish their candidate contributions from Chen's prior work and other related results. The OP2 proof is an analytic research claim awaiting independent review, not a Lean-certified result. Each negative or positive theorem has delimited assumptions; the repository does not establish a universal neural-training or world-model verdict.

## Reproduce the checks

All seven studies include Python verification scripts, outputs, figures, dependencies, and SHA-256 integrity manifests. No external data or GPU is required.

| Study directory | Verification commands |
| --- | --- |
| [JEPAPhase](studies/JEPAPhase) | `python verify.py` |
| [JEPAPhase2](studies/JEPAPhase2) | `python verify_extension.py` |
| [JEPALimitsV3](studies/JEPALimitsV3) | `python verify.py`; `python exact_certificates.py` |
| [JEPABatchBoundary](studies/JEPABatchBoundary) | `python verify.py` |
| [JEPARateDistortion](studies/JEPARateDistortion) | `python verify.py` |
| [JEPACapacity](studies/JEPACapacity) | `python verify.py` |
| [JEPAUniversality](studies/JEPAUniversality) | `python verify.py` |

Run from the chosen study directory:

```bash
sha256sum -c SHA256SUMS
python -m pip install -r requirements.txt
# Run the verification commands for that study from the table above.
```

Check the manifest before regenerating outputs: generated figures may differ in file metadata across software environments. The scripts provide numerical consistency checks and exact rational certificates for selected constructions, not machine-checked formal proofs of the general theorems.

## Open scientific questions

- Independently review VII's continuous-host entropy argument, atomic and continuous achievability, isospectral landscape equivalence and regularity bounds; investigate mixed/singular host geometries, the atomic matched-noisy nonlinear case, and actual trainable architectures.
- Independently review the OP2 proof and the multi-context capacity converse and achievability, and assess their priority.
- Independently review all proof steps and reconcile candidate results with the closest prior work, especially Chen's follow-up on predictive representations, predictive-state representations, and MDP bisimulation.
- Compare the full text of the manuscript on temporal action structure and predictive-state identifiability; access was blocked by browser verification at preparation time.
- Generalize beyond the specified population, exact whitening/Gaussianity, stationary kernels, and calibrated action models; investigate finite samples, approximation, and neural learning.
- Test the actual reference widths and real stochastic training and separate loss-facing projector, frozen projector, and evaluation backbone before claiming broader practical relevance.
