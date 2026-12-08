# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

Only Julia standard-library functionality is used.

External inputs and outputs use SI units except for `sigma_A`:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Segment diameter: Å
- Segment energy parameter: epsilon/k in K
- Molar mass: g/mol
- Residual enthalpy: J/mol
- Residual entropy: J/(mol K)

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`
- `1 Å = 1e-10 m`

The residual entropy uses the pressure-temperature convention from the supplied appendix:

`Sres/R = -T*(dares/dT) - ares + log(Z)`.

Public interfaces are `evaluate_pressure`, `evaluate_state`, and `bubble_point`, as declared in `submission.toml`. Valid phases are `"stable"`, `"vapor"`, and `"liquid"`. Compositions must be nonnegative and sum-normalized; `kij` must be symmetric with zero diagonal. Association and polar terms are outside scope.