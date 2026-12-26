# JEPA Foundations

Mathematical research on Joint-Embedding Predictive Architectures (JEPAs) and predictive world models: identifiability, coordinate ambiguity, optimizer structure, decision sufficiency, and the mathematical limits of actual training objectives.

[简体中文](README.zh-CN.md)

> **Research status:** AI-assisted research drafts, with analytical proofs and reproducible synthetic checks under explicitly stated assumptions. They are not peer-reviewed, do not claim historical priority, and do not establish the success or failure of every JEPA architecture.

## Choose a question

These links open the papers. The full catalog below also links to the source files, audits and reproduction guides.

| Research question | Papers |
| --- | --- |
| Does accurate prediction identify unique coordinates? When can a finite linear model read them out? | [I · Coordinate ambiguity](studies/JEPAPhase/manuscript.pdf) · [II · Finite readouts](studies/JEPAPhase2/extension.pdf) |
| Does the prediction objective preserve what a decision requires? What changes when the encoder can use the full batch? | [III · Decision sufficiency](studies/JEPALimitsV3/manuscript.pdf) · [IV · Batch coupling](studies/JEPABatchBoundary/manuscript.pdf) |
| How much extra prediction loss does it cost to retain decision information under noise? | [V · Cost of a decision](studies/JEPARateDistortion/manuscript.pdf) · [VI · Information capacity](studies/JEPACapacity/manuscript.pdf) |
| Can identical losses hide different information capacities? When can more observations or external reference signals resolve ambiguity? | [VII · Identical losses](studies/JEPAUniversality/manuscript.pdf) · [VIII · Observation order](studies/JEPAPredictiveOrder/manuscript.pdf) · [IX · Endogenous targets](studies/JEPAEndogenousLimits/manuscript.pdf) |
| Can a planner predict the mean outcome exactly and still choose the action less likely to reach its goal? | [X · Goal planning](studies/JEPAGoalGeometry/manuscript.pdf) |

## Research manuscripts (ranked by provisional importance and level)

Ranked by provisional scientific importance and level, with the most foundational result first within a tied level. Stage numbers retain the original research chronology. IX ranks first for its objective-independent whole-latent-law obstruction and explicit anchor repair. VIII addresses information-access limits, while VII establishes a geometry-dependent capacity separation. X ranks first among the A+ candidates for its direct connection to the deployed planning rule in LeWorldModel and its sharp geometric regret law.

| Study | Manuscript and related files | Main research question and results | Provisional level |
| --- | --- | --- | --- |
| **IX. The Endogenous-Target Identification Barrier** | [Paper (PDF)](studies/JEPAEndogenousLimits/manuscript.pdf) · [LaTeX](studies/JEPAEndogenousLimits/manuscript.tex) · [Study & reproducibility](studies/JEPAEndogenousLimits/README.md) · [Novelty audit](studies/JEPAEndogenousLimits/novelty_audit.md) · [Proof audit](studies/JEPAEndogenousLimits/proof_audit.md) | Can complete latent interventional laws identify decision-relevant information? Exact delayed-code equivalence for endogenous-law objectives in a shift-closed controlled world; finite and continuous bottleneck variants, necessary and sufficient fixed-mean anchor rank, uniform frozen-sketch certificates and sharp task-comparison calibration. | **A+ / S-level research candidate** |
| **VIII. The Order of Predictive Learning** | [Paper (PDF)](studies/JEPAPredictiveOrder/manuscript.pdf) · [LaTeX](studies/JEPAPredictiveOrder/manuscript.tex) · [Study & reproducibility](studies/JEPAPredictiveOrder/README.md) · [Novelty audit](studies/JEPAPredictiveOrder/novelty_audit.md) · [Proof audit](studies/JEPAPredictiveOrder/proof_audit.md) | When do legally accessible raw observations identify control? Exact causal value and minimax regret criteria, indistinguishable low-order controlled worlds, sharp noisy masking/exposure tradeoffs, and anchored or recurrent escape under explicit access restrictions. | **A+ / S-level research candidate** |
| **VII. Identical Predictive Landscapes, Different Information Capacities** | [Paper (PDF)](studies/JEPAUniversality/manuscript.pdf) · [LaTeX](studies/JEPAUniversality/manuscript.tex) · [Study & reproducibility](studies/JEPAUniversality/README.md) · [Novelty audit](studies/JEPAUniversality/novelty_audit.md) · [Proof audit](studies/JEPAUniversality/proof_audit.md) | Can the entire affine prediction-loss landscape determine robust task information? Identically isospectral Gaussian and Poisson worlds have unitarily equivalent white affine losses but distinct exact noisy-information frontiers; establishes a strongly log-concave continuous-host universality class, lattice-host linear achievability, a nonexpansive-encoder separation, and sharp readout-resolution exponent. | **A+ / S-level research candidate** |
| **VI. The Information Capacity of Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPACapacity/manuscript.pdf) · [LaTeX](studies/JEPACapacity/manuscript.tex) · [Study & reproducibility](studies/JEPACapacity/README.md) · [Novelty audit](studies/JEPACapacity/novelty_audit.md) · [Proof audit](studies/JEPACapacity/proof_audit.md) | What is the exact information capacity of a near-optimal multi-context JEPA objective? A sharp loss-budget capacity law for stationary product worlds, nonreversible open-loop action kernels and four prediction-head classes; a fraction-of-tasks price, a matched-noise information cost, and a nonexpansive whitened Gaussian encoder rigidity boundary. | **A+ / S-level research candidate** |
| **X. The Geometry of Impossible Goal Planning** | [Paper (PDF)](studies/JEPAGoalGeometry/manuscript.pdf) · [LaTeX](studies/JEPAGoalGeometry/manuscript.tex) · [Study & reproducibility](studies/JEPAGoalGeometry/README.md) · [Verification log](studies/JEPAGoalGeometry/verification.txt) | Can exact Bayes-mean prediction and exact latent-distance planning still fail? Exact worst-case terminal goal-success regret for any distinct normed code, the sharp Euclidean regular-simplex minimax constant, a fixed-dimension sharp asymptotic exponent, and norm-dependent/variance repair. A fixed finite context-menu world approximates the lower bound for every embedding. | **A+ candidate** |
| **V. The Price of Decision Information in Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPARateDistortion/manuscript.pdf) · [LaTeX](studies/JEPARateDistortion/manuscript.tex) · [Study & reproducibility](studies/JEPARateDistortion/README.md) · [Novelty audit](studies/JEPARateDistortion/novelty_audit.md) · [Proof audit](studies/JEPARateDistortion/proof_audit.md) | What is the exact excess prediction cost of preserving a specified decision risk through noise? Proposed analytic resolution of Chen’s OP2 (JointPrice), sharp joint width/noise rate–distortion constants, a factor-of-two split between affine and clean unrestricted heads, and a matching constructive encoder. | **A+ candidate** |
| **IV. The Mathematical Limits of Joint-Embedding Predictive Architectures IV: The Batch-Coupling Boundary** | [Paper (PDF)](studies/JEPABatchBoundary/manuscript.pdf) · [LaTeX](studies/JEPABatchBoundary/manuscript.tex) · [Study & reproducibility](studies/JEPABatchBoundary/README.md) · [Novelty audit](studies/JEPABatchBoundary/novelty_audit.md) · [Proof audit](studies/JEPABatchBoundary/proof_audit.md) | What changes when the training projector depends on the entire batch? Complete finite-codebook pooled optimizer and decision tests; pointwise versus batch-coupled Gaussian penalty limits; explicit two-BatchNorm rank construction and independent-companion diagnostic. | **A− / A candidate** |
| **III. The Mathematical Limits of Joint-Embedding Predictive Architectures** | [Paper (PDF)](studies/JEPALimitsV3/manuscript.pdf) · [LaTeX](studies/JEPALimitsV3/manuscript.tex) · [Study & reproducibility](studies/JEPALimitsV3/README.md) · [Novelty audit](studies/JEPALimitsV3/novelty_audit.md) · [Proof audit](studies/JEPALimitsV3/proof_audit.md) | What does the learned-target JEPA objective enforce about task and decision sufficiency? Exact optimizer partitions, sharp collision versus near-collision thresholds, all-near-optima decision calibration, finite-group head capacity, and sharp noise/control separations under stated models. | **A− / A candidate** |
| **II. The Compactness Boundary of Predictive World Models** | [Paper (PDF)](studies/JEPAPhase2/extension.pdf) · [LaTeX](studies/JEPAPhase2/extension.tex) · [Study & reproducibility](studies/JEPAPhase2/README.md) · [Second-pass review and priority audit](studies/JEPAPhase2/review_audit.md) | When can a finite-dimensional linear dictionary recover all admissible predictive representations? Essential-spectrum and compactness boundaries, shared-action recovery certificates, smooth coordinate ambiguity, and a sharp minimax anchor risk for a specified gauge class. | **B+** |
| **I. Identifiability and Infinite Gauge Ambiguity in Joint-Embedding Predictive World Models** | [Paper (PDF)](studies/JEPAPhase/manuscript.pdf) · [LaTeX](studies/JEPAPhase/manuscript.tex) · [Study & reproducibility](studies/JEPAPhase/README.md) · [Preliminary novelty audit](studies/JEPAPhase/novelty_audit.md) | When is a linear representation globally optimal, and can prediction identify physical coordinates? An exact condition in a Gaussian persistence model and infinitely many observationally indistinguishable, mutually linearly orthogonal Gaussian coordinate systems. | **B+** |

**Level convention:** The levels are provisional internal research assessments, not peer-review verdicts, venue predictions, or measured impact. B+ indicates a valuable theoretical contribution with restricted scope and unresolved novelty checks. A− / A candidate indicates a broader foundational claim with substantial analytic support that still needs independent proof, priority, and empirical review. A+ candidate denotes a proposed solution to a substantive open mathematical question or a broader sharp theorem. A+ / S-level research candidate identifies the strongest direction for foundational impact, not an awarded S-level grade. None of the ten studies is certified as an S-level historical breakthrough.

## Selected mathematical results

- Exact complete-latent-law delayed-code equivalence in a shift-closed controlled innovation world, continuous saturated-bottleneck stability, and minimal external mean-anchor repair with uniform sketch guarantees. The result concerns objectives invariant under the stated law equivalence, not every goal-conditioned or externally anchored JEPA.
- Exact finite causal value/decision identification criteria, raw observation-order separations, and sharp masking and exposure formulas with explicitly defined access restrictions. Nominal token masking alone does not determine accessible order.

- Exact isospectral Gaussian/Poisson separation: the entire white affine prediction-loss landscape can be equivalent while noisy task-information frontiers differ; non-Gaussian continuous universality, atomic linear achievability, and encoder/readout regularity boundaries under stated assumptions.
- Exact multi-context information capacity in stationary product worlds, including nonreversible open-loop kernels and clean or deployment-matched noisy training heads; a sharp decision-fraction price, high-frequency necessity, and a separate nonexpansive Gaussian architecture boundary.
- Exact oracle mean-distance planning regret: even an injective representation and a Bayes-optimal mean predictor may select a suboptimal stochastic terminal-goal action. For n distinct outcomes, unrestricted Euclidean dimension still leaves a worst-case regret of at least 1 − sqrt(n/[2(n−1)]); fixed dimension gives a sharp asymptotic approach to unit regret as n grows, under the stated menu experiment.
- Proposed resolution of Chen’s public JointPrice conjecture (OP2), determining its joint width/noise limit and generalizing it to bounded decision losses and two head classes with a sharp factor-of-two separation.

- An exact linear population-optimality criterion in a particular Gaussian persistence model, and infinitely many coordinate systems indistinguishable by observational prediction.
- An essential-spectrum boundary for universal finite-dimensional readout of whitened predictive frames, with explicit compact-operator capacity bounds and controlled-action recovery certificates.
- Sharp spectral thresholds distinguishing actual information loss, arbitrarily weak separation, linear decoding, and coordinate nonidentifiability. Under specified finite stationary models, necessary-and-sufficient criteria link near-optimal learned signatures to decision regret; finite group actions yield an exact affine-predictor capacity boundary.
- A finite multiset-type characterization of pooled batch-dependent global optima and decision sufficiency; in the fixed-dimensional Gaussian characteristic-function objective, pointwise and batch-dependent encoders have different scaled asymptotic optima. An explicit two-BN topology demonstrates loss-facing projection failure in a specified finite shuffled dataset, not failure of the frozen evaluation backbone.

The studies are complementary. Parts III–IX explicitly distinguish their candidate contributions from Chen's prior work and other related results; X compares the candidate geometric planning theorem with existing decision-metric and goal-conditioned planning research. The OP2 proof is an analytic research claim awaiting independent review, not a Lean-certified result. Each negative or positive theorem has delimited assumptions; the repository does not establish a universal neural-training or world-model verdict.

## Reproduce the checks

All ten studies include Python verification scripts, outputs, dependencies, and SHA-256 integrity manifests; figures are included where applicable. No external data or GPU is required.

| Study directory | Verification commands |
| --- | --- |
| [JEPAPhase](studies/JEPAPhase) | `python verify.py` |
| [JEPAPhase2](studies/JEPAPhase2) | `python verify_extension.py` |
| [JEPALimitsV3](studies/JEPALimitsV3) | `python verify.py`; `python exact_certificates.py` |
| [JEPABatchBoundary](studies/JEPABatchBoundary) | `python verify.py` |
| [JEPARateDistortion](studies/JEPARateDistortion) | `python verify.py` |
| [JEPACapacity](studies/JEPACapacity) | `python verify.py` |
| [JEPAUniversality](studies/JEPAUniversality) | `python verify.py` |
| [JEPAPredictiveOrder](studies/JEPAPredictiveOrder) | `python verify.py`; `python exact_certificates.py` |
| [JEPAEndogenousLimits](studies/JEPAEndogenousLimits) | `python verify.py` |
| [JEPAGoalGeometry](studies/JEPAGoalGeometry) | `python verify.py` |

Run from the chosen study directory:

```bash
sha256sum -c SHA256SUMS
python -m pip install -r requirements.txt
# Run the verification commands for that study from the table above.
```

Check the manifest before regenerating outputs: generated figures may differ in file metadata across software environments. The scripts provide numerical consistency checks and exact rational certificates for selected constructions, not machine-checked formal proofs of the general theorems.

## Open scientific questions

- Independently review X's convex-geometric minimax and packing arguments; investigate continuous goal neighborhoods, actual trained mean/median predictors, and goal-specific value or variance corrections. The theorem concerns worst-case stochastic terminal success, not measured robotics performance.

- Independently review VIII and IX, especially continuous degree-based stability and the admissible-class assumptions; connect the invariance theorem to actual context/target views, goal-conditioned planning and finite-sample neural optimization. Distinguish partial-monitoring observability, causal representation identification and task sufficiency from the new scoped results.

- Independently review VII's continuous-host entropy argument, atomic and continuous achievability, isospectral landscape equivalence and regularity bounds; investigate mixed/singular host geometries, the atomic matched-noisy nonlinear case, and actual trainable architectures.
- Independently review the OP2 proof and the multi-context capacity converse and achievability, and assess their priority.
- Independently review all proof steps and reconcile candidate results with the closest prior work, especially Chen's follow-up on predictive representations, predictive-state representations, and MDP bisimulation.
- Compare the full text of the manuscript on temporal action structure and predictive-state identifiability; access was blocked by browser verification at preparation time.
- Generalize beyond the specified population, exact whitening/Gaussianity, stationary kernels, and calibrated action models; investigate finite samples, approximation, and neural learning.
- Test the actual reference widths and real stochastic training and separate loss-facing projector, frozen projector, and evaluation backbone before claiming broader practical relevance.
