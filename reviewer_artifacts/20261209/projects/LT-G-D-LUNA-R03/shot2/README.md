# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory equation of state.

Only Julia standard-library functionality is used. External inputs are SI:
temperature in K, pressure in Pa, molar density in mol/m³, molar mass in
g/mol, and residual properties in J/mol or J/(mol K). Segment diameter
`sigma_A` is supplied in angstrom. The energy parameter `epsilon_K` is
epsilon divided by Boltzmann's constant and is supplied in K.

The public entry points are:

```julia
using PCSAFT

state = evaluate_state(
    298.15, 1.0e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)

p = evaluate_pressure(
    298.15, 400.0, [0.5, 0.5],
    [1.2414, 1.0], [3.2992, 3.7039],
    [89.223, 150.03], [0.03 0.03; 0.03 0.03]
)

bubble = bubble_point(
    300.0, [0.5, 0.5],
    [1.0, 2.002], [3.7039, 3.6184],
    [150.03, 208.11], [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

`evaluate_state` accepts phase `"vapor"`, `"liquid"`, or `"stable"` and
returns density, mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
`converged` flag.

`evaluate_pressure` evaluates the equation of state at a specified molar
density and returns pressure, compressibility factor, residual Helmholtz
energy, and convergence status.

`bubble_point` solves the isothermal binary liquid-to-vapor fugacity
equalities and returns pressure, normalized vapor composition, and both phase
densities.

The implementation follows Gross and Sadowski (2001), including the
hard-sphere reference, chain, and first- and second-order dispersion terms.
Residual entropy is reported using the fixed-density residual Helmholtz
relation:

`s_res/R = -T * (∂a_res/∂T)_rho,x - a_res`.

The exact contract gas constant is
`R = 8.31446261815324 J/(mol K)`, and Avogadro's constant is
`6.02214076e23 mol^-1`.