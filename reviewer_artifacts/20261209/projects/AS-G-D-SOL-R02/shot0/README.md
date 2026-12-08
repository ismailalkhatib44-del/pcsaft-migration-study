# PCSAFT.jl

A self-contained implementation of the original Gross–Sadowski
non-associating perturbed-chain SAFT equation of state for pure fluids
and binary mixtures.

The implementation uses only Julia's standard library. Association,
dipolar, and quadrupolar contributions are intentionally outside its
scope.

## Units and conventions

All public interfaces use:

- temperature in K
- pressure in Pa
- molar density in mol/m3
- mass density in kg/m3
- residual energies in J/mol
- residual entropy in J/(mol K)
- molar mass in g/mol
- `sigma_A` in angstrom
- `epsilon_K` as epsilon/k in K

The gas constant is exactly `8.31446261815324 J/(mol K)`. Avogadro's
constant is `6.02214076e23 mol^-1`. Internally, molecular number density
is expressed in inverse cubic angstrom where required by the published
PC-SAFT equations.

`Sres_J_mol_K` is the isochoric residual entropy
`-(d Ares/dT)_(V,n)`, matching the supplied public reference values.
The residual Gibbs energy used to select a stable density root follows
`Ares/(RT) + Z - 1 - log(Z)`.

Inputs are normalized to unit mole-fraction sum. Invalid dimensions,
nonpositive physical parameters, nonsymmetric `kij`, or a nonzero
`kij` diagonal raise a clear exception. A physically unsuccessful
density or phase-equilibrium calculation returns `converged=false`.

## Loading

From the project root:

    using Pkg
    Pkg.activate(".")
    using PCSAFT

## Fixed-density pressure

    T = 298.15
    rho = 411.07
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    result.P_Pa
    result.Z
    result.Ares_J_mol

## Homogeneous state

    molar_mass = [16.0425]

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon,
        molar_mass, kij, "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result contains `rho_mol_m3`, `mass_density_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`.

When several density roots exist, `"vapor"` selects the lowest-density
root and `"liquid"` the highest-density root. `"stable"` compares their
molar residual Gibbs energies.

## Binary bubble point

    xL = [0.5, 0.5]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    molar_mass = [16.0425, 44.0956]
    kij = [0.0 0.0; 0.0 0.0]

    bubble = bubble_point(
        300.0, xL, m, sigma, epsilon, molar_mass, kij
    )

A successful result contains the bubble pressure, normalized vapor
composition, and liquid and vapor molar densities. Supercritical states
or cases for which distinct phase roots cannot be established return
`converged=false`.

## Numerical behavior

Density roots are bracketed throughout the physical packing-fraction
range and refined by bisection. Fugacity coefficients are obtained from
mole-number derivatives of the residual Helmholtz energy. Caloric
properties use a fourth-order centered temperature derivative at fixed
molar density. Bubble points satisfy component fugacity equality using
phase-specific density roots and a bracketed pressure iteration.