# PCSAFT.jl

A self-contained Julia implementation of the non-associating
perturbed-chain SAFT equation of state described by Gross and Sadowski
(2001). It uses explicit component parameters and supports pure fluids
and binary mixtures. Association and polar contributions are outside
scope.

## Units

Inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

    using Pkg
    Pkg.activate(".")
    using PCSAFT

Only Julia standard-library functionality is used.

## Fixed-density pressure

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    kij = [0.0 0.03; 0.03 0.0]

    result = evaluate_pressure(
        298.15, 1000.0, x, m, sigma, epsilon, kij
    )

## Homogeneous state

    molar_mass = [28.0134, 16.0425]

    state = evaluate_state(
        298.15,
        2.0e6,
        x,
        m,
        sigma,
        epsilon,
        molar_mass,
        kij,
        "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result includes molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, packing fraction, pressure residual, and a
`converged` flag.

## Binary bubble point

    bubble = bubble_point(
        110.0,
        [0.5, 0.5],
        m,
        sigma,
        epsilon,
        molar_mass,
        kij
    )

The bubble solver simultaneously enforces pressure equality and both
component-fugacity equalities. It uses a parameter-independent
multistart set spanning liquid-like and vapor-like packing fractions,
then verifies that the result corresponds to the outer liquid and
vapor density roots. The result contains bubble pressure, normalized
vapor composition, phase densities, equilibrium residuals, and a
`converged` flag.

Inputs are dimension-checked. Temperatures, pressures, densities, and
component parameters must be positive; compositions must be
nonnegative and sum to one; `kij` must be symmetric with a zero
diagonal. Failed numerical calculations report `converged=false`.