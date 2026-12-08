# PCSAFT.jl

Self-contained Julia implementation of the non-associating
perturbed-chain SAFT equation of state of Gross and Sadowski (2001).
It supports pure fluids and binary mixtures using explicit component
parameters. Association and polar contributions are outside scope.

Only Julia standard-library functionality is used.

## Units

External inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar-mass input: g/mol
- `sigma_A`: angstrom

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Interfaces

The manifest exposes:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`.

Example:

    using PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon,
        molar_mass, kij, "stable"
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, molar_mass, kij
    )

The bubble solver operates in bounded liquid-packing,
vapor-packing, and vapor-composition coordinates. It uses physically
distributed multistart seeds, supports either component ordering, and
falls back to fine composition continuation. Accepted results are
checked against independently bracketed outer liquid and vapor density
roots. Unsuccessful numerical calculations return `converged=false`.