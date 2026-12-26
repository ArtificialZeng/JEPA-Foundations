# Study X candidate: The Geometry of Impossible Goal Planning

Public research note, 26 December 2026. The note analyzes the squared-regression and terminal squared-Euclidean-distance planning composition used by LeWorldModel, in an idealized fully observed stochastic terminal-decision experiment. It grants the true conditional mean and exact planning optimization.

- Exact worst-case goal-probability regret for every distinct fixed code: 1 minus the minimum relative vertex-to-opposite-hull distance.
- Unlimited dimension: the optimal worst-case regret for n goals is 1-sqrt(n/(2(n-1))), attained only by regular simplices. Fixed dimension d>=2: the optimal remaining fraction is of order n^(-2/(d-1)), with explicit dimension-dependent constants.
- A single finite context-menu world approximates the bound for every embedding; a norm-dependent calibration condition and variance repair are analyzed separately.
- 10,242 deterministic supporting assertions, including numerical convex-hull projection KKT checks, explicit simplex/polygon calculations and finite rational grid enumeration. No neural training, data or formal proof certification.

The theorem is not a universal statement about every JEPA, actual robot success rates, or average-context regret. It is a new scoped candidate, still awaiting independent review and deeper priority investigation.

Reproduction:

    sha256sum -c SHA256SUMS
    python -m pip install -r requirements.txt
    python verify.py
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
    pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
