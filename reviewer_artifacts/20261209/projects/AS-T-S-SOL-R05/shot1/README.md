# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the
non-associating PC-SAFT equation of state of Gross and Sadowski (2001).
It supports pure fluids and binary mixtures using explicit component
parameters. Association and polar terms are outside scope.

The implementation uses only Julia standard-library functionality.

## Units

Inputs and outputs use SI units except `sigma_A`, which is supplied in
angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

Constants are `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`.

`Ares_J_mol` is residual molar Helmholtz energy. Residual enthalpy uses

`Hres/(RT) = -T*(d ares/dT)_rho,x + Z - 1`.

Residual entropy is relative to the ideal gas at the same temperature
and molar density:

`Sres/R = -T*(d ares/dT)_rho,x - ares`.

## Usage

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. Stable
selection compares all density roots using molar Gibbs energy.
Unsuccessful calculations return `converged=false` with non-finite
result fields. Invalid dimensions, compositions, parameters, and
nonpositive state variables raise clear argument errors.

The manifest is `submission.toml`, and the entry file is
`src/TitanPCSAFT.jl`.