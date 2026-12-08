# PCSAFTTitan.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001). It supports explicit
one- and two-component parameters, homogeneous pressure/density calculations,
fugacity coefficients, residual properties, and binary bubble points.

The implementation uses only Julia Base. Association and polar contributions
are intentionally outside its scope.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- `epsilon_K`: epsilon/k_B in K
- molar mass input: g/mol

The gas constant is exactly `8.31446261815324 J/(mol K)`. The Avogadro
constant used for conversion to molecular number density is
`6.02214076e23 mol^-1`.

`Ares_J_mol` is the residual Helmholtz energy. `Hres_J_mol` follows the
Gross-Sadowski Helmholtz derivative relation. `Sres_J_mol_K` is the isochoric
residual entropy, `-(partial Ares/partial T)_V,x`, consistent with the supplied
reference values.

## Loading

From the project directory:

    julia --project=. -e 'using PCSAFTTitan'

## Fixed-density pressure

    using PCSAFTTitan

    T = 298.15
    rho = 411.0
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

## Homogeneous state

    molar_mass = [16.0425]

    state = evaluate_state(
        T, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, `Z`, residual properties, `lnphi`, `phi`,
packing fraction, and `converged`.

## Binary bubble point

    T = 110.0
    xL = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        T, xL, m, sigma, epsilon, molar_mass, kij
    )

Inputs are validated for dimensions, normalization, positivity, symmetry, and
zero interaction-parameter diagonal. Failed numerical phase or bubble-point
searches return `converged = false` and nonphysical scalar outputs as `NaN`.