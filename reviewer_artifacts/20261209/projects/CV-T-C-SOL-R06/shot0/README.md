# PCSAFTModern

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The package accepts explicit component parameters and has no external dependencies. Association and polar contributions are intentionally outside scope.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass input: g/mol
- energies: J/mol
- entropy: J/(mol K)

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

`Ares_J_mol` is residual Helmholtz energy. `Hres_J_mol` is calculated from the fixed-density temperature derivative of residual Helmholtz energy plus the residual pressure contribution. `Sres_J_mol_K` is the corresponding fixed-density residual entropy.

## Usage

    using PCSAFTModern

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon,
        molar_mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        298.15, 800.0, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, molar_mass, kij
    )

For subcritical conditions, `"vapor"` selects the lowest-density pressure root and `"liquid"` selects the highest-density root. `"stable"` selects the candidate with the lowest molar Gibbs energy. Failed numerical phase or bubble calculations return `converged = false`; malformed or nonphysical inputs raise a clear exception.

The implementation follows the supplied Gross–Sadowski equations, including temperature-dependent hard-sphere diameters, BMCSL hard-chain terms, universal dispersion coefficients, Lorentz–Berthelot mixing, and symmetric binary interaction parameters. The fixed-density thermodynamic identities and density-root selection were reviewed against the supplied reference conventions.