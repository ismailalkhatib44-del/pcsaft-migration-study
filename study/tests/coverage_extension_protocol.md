# Prospective acceptance-coverage experiment

This hypothesis was formulated after inspecting the earlier study. Its results
are a new experiment, not a retrospective reclassification of the 220 lineages.

## Question and design

Does adding disclosed fugacity and phase-equilibrium examples improve accuracy on
undisclosed phase equilibria at different temperatures/compositions?

120 fresh originals: two models (GPT-6 Astra and GPT-5.6 Sol), three full-package
bases (Gross, Titan, source-free with paper), two public gates, ten independent
repeats per cell. All use the same single prompt and high reasoning. Randomize
the 12 cells within repeat blocks with seed 20260917. This is a separate experiment
from the 120-run temporal comparison and does not reuse its control runs.

Control: original public density/Z/caloric suite and original stopping rule.
Augmented: original suite plus six disclosed component-fugacity states and nine
disclosed binary bubble examples across N2/CH4, CH4/propane, propane/n-hexane.
Both arms receive the same migration contract; only development evidence and the
associated acceptance gate differ. Freeze the exact supplementary values before
generating any candidate. The intervention is the package of examples plus feedback;
it cannot disentangle those components without another randomized factor.

Up to five repair opportunities, first complete assigned-gate success retained.
No additional private-informed repair. Primary estimand is unconditional complete
fresh-holdout VLE success at the final selected artifact (all randomized runs).
Secondary: point/curve distributions, initial holdout success, original-public
success, assigned-public success, repair burden, and resource cost. Conditional
private success is supplementary because assignment changes public selection.

## Reference and holdout firewall

Public phase examples are deliberately disclosed historical reference points;
they must not appear in the fresh holdout. Public fugacity states use the existing
public state inputs and explicit parameters with newly computed Clapeyron phi.

Fresh attempted holdout: five 7-composition curves, N2/CH4 at 115 and 125 K,
CH4/propane at 225 K, propane/n-hexane at 330 and 350 K. Liquid compositions are
0.15,0.25,0.40,0.50,0.60,0.75,0.85. These are not the historical curve temperatures.
Use the same explicit pure parameters and kij conventions. Avoid candidate-based
case selection: qualify references before any model call. Each point requires
positive finite pressure/densities, rhoL>rhoV, closure <=1e-10, and liquid/vapor
pressure and component fugacity residuals <=1e-7. Cross-check each center with both
FugBubblePressure and ChemPotBubblePressure (P relative and y absolute <=1e-5).
Require at least five accepted points per curve including points either side of
0.5. Record all excluded reference attempts and apply the same accepted registry
to both arms. If fewer than three systems qualify, pause for a documented protocol
amendment before generation. No candidate exists at this decision point.

Bubble tolerances: P 0.5% +1000 Pa; y absolute 0.001; each phase density 0.5% +0.1
mol/m3. Fugacity: 0.1% +1e-5. Complete identifiers, finite values and true convergence
are required. Changes after freeze must be separately documented.

## Analysis and resource boundary

Report per-cell exact intervals, model-stratified coverage contrasts and their
interaction with source. Cluster point summaries by artifact. Preserve uncertainty
at ten repeats; exploratory contrasts are not independent discoveries. Compare
assigned-gate pass rates with caution because the augmented gate is harder.
Julia execution is sequential and uses the existing pinned environment without
installing or upgrading packages. Generation may start only after reference
qualification, input freeze and scorer-control checks pass.

External historical chronology, experimental-data validation, and human comparative
effort are outside what this randomized extension can establish.
