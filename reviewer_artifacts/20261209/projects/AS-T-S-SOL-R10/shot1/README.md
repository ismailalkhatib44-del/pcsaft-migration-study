# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating
Gross-Sadowski PC-SAFT equation of state for pure fluids and mixtures. It uses
only Julia Base and requires explicit component parameters rather than compound
names or lookup tables.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). `sigma_A` is
supplied in angstrom and `epsilon_K` is epsilon divided by Boltzmann's constant
in kelvin. Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

The manifest is `submission.toml`; the entry file is
`src/TitanPCSAFT.jl`. It exports:

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`phase` must be `"stable"`, `"vapor"`, or `"liquid"`. Returned state data include
molar density, mass density, compressibility factor, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and convergence
status.

Example:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

The implementation validates dimensions, normalized compositions, positive
thermodynamic inputs, symmetric interaction matrices, and zero interaction
diagonals. Association and polar contributions are outside scope.