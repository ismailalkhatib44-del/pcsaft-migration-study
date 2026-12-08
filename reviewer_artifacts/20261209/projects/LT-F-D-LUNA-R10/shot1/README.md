# PCSAFT

This project implements the non-associating perturbed-chain SAFT equation of
state of Gross and Sadowski using only Julia standard-library functionality.

The implementation accepts explicit component parameters and supports one- and
two-component systems. Association and polar contributions are intentionally
not included.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- mass density: kg/m^3
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment diameter `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The model uses

```text
R  = 8.31446261815324 J/(mol K)
N_A = 6.02214076e23 mol^-1
```

The public entry points are listed in `submission.toml`.

The implementation uses the Gross–Sadowski hard-chain reference,
temperature-dependent segment diameter, perturbation power series, SI density
conversion, residual thermodynamic properties, fugacity coefficients, and
binary bubble-point calculations.

Invalid inputs raise `ArgumentError`. Numerical failures are returned with
`converged = false`.