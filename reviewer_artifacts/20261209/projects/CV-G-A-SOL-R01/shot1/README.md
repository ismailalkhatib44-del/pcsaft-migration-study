# GrossPCSAFT

`GrossPCSAFT` is a dependency-free Julia implementation of the original non-associating Gross–Sadowski (2001) PC-SAFT equation of state for pure fluids and binary mixtures.

Public entry points:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K), except that `sigma_A` is supplied in angstrom and `epsilon_K` is ε/k in kelvin. Mole fractions are normalized internally. `kij` must be symmetric with a zero diagonal.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mw, kij
    )

Density calculations locate physical pressure roots. Vapor selects the lowest-density root, liquid selects the highest-density root, and stable selects the root with the lower residual Gibbs energy. The upper density search remains strictly below the PC-SAFT packing-fraction domain boundary.

The manifest is `submission.toml`, and the entry file is `src/GrossPCSAFT.jl`.