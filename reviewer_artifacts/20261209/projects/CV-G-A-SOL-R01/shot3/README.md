# GrossPCSAFT

`GrossPCSAFT` is a self-contained Julia implementation of the original non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures. It uses only the Julia standard library.

Public entry points:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicitly named `sigma_A` input is in angstrom, while `epsilon_K` is ε/k in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Mole fractions are normalized internally. Parameters remain fully explicit and arbitrary; no compound-name or public-case lookup is used. `kij` must be symmetric with a zero diagonal.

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

    pressure = evaluate_pressure(
        298.15, 822.0, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mw, kij
    )

Density calculations search physical pressure roots below the PC-SAFT packing-fraction boundary. The liquid-root search traverses high-density nonmonotonic regions until it identifies a positive-compressibility pressure crossing, including cases where the extrapolated equation becomes negative near the packing boundary. `"vapor"` selects the lowest-density root, `"liquid"` selects the high-density root, and `"stable"` compares residual Gibbs energies when distinct roots exist.

`Sres_J_mol_K` follows the residual Helmholtz temperature-derivative convention used by the supplied scientific material. Bubble calculations solve equality of component fugacities while independently selecting liquid and vapor roots.

The submission manifest is `submission.toml`; the loadable entry file is `src/GrossPCSAFT.jl`.