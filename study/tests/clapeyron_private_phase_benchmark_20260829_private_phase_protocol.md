# Clapeyron private phase-equilibrium benchmark protocol

This post-hoc private benchmark is applied only to already frozen migration artifacts. The cases and expected outputs were not supplied during generation or public repair. No repair, regeneration, or artifact modification is permitted after evaluation.

## Reference scope

Clapeyron.jl PCSAFT is executed with the exact explicit `m`, `sigma`, `epsilon/k`, molar-mass, and symmetric `kij` values in `reference_cases.csv`. Six isothermal P-x-y curves are attempted: N2/CH4 at 110 and 120 K, CH4/propane at 230 and 270 K, and propane/n-hexane at 320 and 360 K. Each curve contains seven liquid compositions.

## Reference acceptance

A reference row is accepted only when all values are finite, pressure is positive, compositions close to unity, `rho_liquid > rho_vapor > 0`, liquid and vapor pressure residuals are at most `1e-7` relative, and each component fugacity-equilibrium residual is at most `1e-7` relative. Failed reference rows are excluded rather than imputed. A curve is plot-qualified only when at least five of seven rows, including compositions on both sides of 0.5, are accepted.

The primary reference method is `FugBubblePressure`, using composition continuation from the central composition. `ChemPotBubblePressure` is used as a cross-method check on the central row of each curve. Method disagreement above `1e-5` relative in pressure or `1e-5` absolute in vapor composition prevents the central row and curve from being treated as cross-method validated.

## Candidate evaluation

The unchanged primary-study original and repair artifacts are evaluated. The already frozen selected-final rule is reported as a view; it is not a new selection based on these private results. Candidate tolerances are 0.5% relative plus 1000 Pa for pressure, 0.001 absolute for each vapor mole fraction, and 0.5% relative plus 0.1 mol/m3 for each phase density. Missing, nonfinite, `converged=false`, duplicate, extra, timed-out, or malformed results fail.

Results are reported separately for bubble-function output and direct `state(...,"liquid")` / `state(...,"vapor")` root densities. This is an implementation-to-implementation PC-SAFT benchmark, not experimental validation.

## Plots

For every plot-qualified curve, generate P-x-y diagrams with Clapeyron bubble (`x1`) and dew (`y1`) branches. Candidate overlays use only finite converged rows. Aggregate plots show the median candidate pressure by source task/model/workflow and a finite range; individual-artifact tables remain available. No curve smoothing may invent missing points.

