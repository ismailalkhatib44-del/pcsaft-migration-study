# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state. It supports explicit
one- and two-component parameters, homogeneous states, fixed-density
pressure calculations, fugacity coefficients, and binary bubble points.

The implementation uses only Julia standard functionality. Association
and polar terms are intentionally outside its scope.

## Units and conventions

External inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and
J/(mol K). `sigma_A` is supplied in angstrom and
`molar_mass_g_mol` in g/mol. `epsilon_K` denotes epsilon divided by
Boltzmann's constant, in kelvin.

Constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

`Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K` are residual
properties relative to an ideal gas at the same temperature and molar
density. Fugacity coefficients are returned as `lnphi`.

## Usage

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    molar_mass = [28.0134]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

A fixed-density calculation is:

    result = evaluate_pressure(
        T, 404.64, x, m, sigma, epsilon, kij
    )

A binary bubble point can be calculated with:

    xL = [0.2, 0.8]
    m2 = [1.2414, 1.0]
    sigma2 = [3.2992, 3.7039]
    epsilon2 = [89.223, 150.03]
    masses2 = [28.0134, 16.0425]
    kij2 = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        110.0, xL, m2, sigma2, epsilon2, masses2, kij2
    )

All compositions must be nonnegative and sum to one. `kij` must be
symmetric with a zero diagonal. Invalid inputs raise clear errors;
numerical failures return `converged = false`.

The manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`. The implementation was self-reviewed against the
provided Gross–Sadowski equations, dimensional conversions, dilute and
dense root selection, pure-fluid limits, and the supplied N2/CH4
parameter conventions.