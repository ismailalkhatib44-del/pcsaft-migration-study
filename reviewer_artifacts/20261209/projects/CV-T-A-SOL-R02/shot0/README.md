# PCSAFT.jl

A self-contained Julia implementation of the non-associating
perturbed-chain SAFT equation of state described by Gross and Sadowski
(2001). It modernizes the supplied Titan Fortran implementation while
using explicit component parameters instead of a compound database.

The package supports pure fluids and binary mixtures. Association and
polar contributions are intentionally outside its scope.

## Units and conventions

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

The gas constant is `8.31446261815324 J/(mol K)`. The exact SI Avogadro
constant, `6.02214076e23 mol^-1`, converts molecular number density to
molar density. The returned residual entropy uses the fixed-temperature,
fixed-molar-density residual convention used by the supplied public
reference states.

## Loading

From the project directory:

    using Pkg
    Pkg.activate(".")
    using PCSAFT

No non-standard dependencies are required.

## Fixed-density example

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    p = evaluate_pressure(298.15, 1000.0, x, m, sigma, epsilon, kij)

## Homogeneous state example

    M = [28.0134, 16.0425]

    s = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, M, kij, "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result includes molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, packing fraction, pressure residual, and a
`converged` flag.

## Binary bubble point

    b = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon, M, kij)

The result contains bubble pressure, normalized vapor composition, both
phase densities, equilibrium residuals, and a `converged` flag.

Inputs are dimension-checked. Temperatures, pressures, densities, and
component parameters must be positive; compositions must be
nonnegative and sum to one; `kij` must be symmetric with a zero
diagonal. Failed numerical calculations return `converged=false`
instead of presenting invalid values as successful results.