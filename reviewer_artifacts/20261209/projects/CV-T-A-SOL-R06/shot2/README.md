# PCSAFT.jl

A self-contained implementation of the non-associating Gross-Sadowski
PC-SAFT equation of state using only Julia standard-library functionality.

The public API is declared in `submission.toml`:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are supplied in angstrom and segment energies as epsilon/k in K.
The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact
Avogadro constant `6.02214076e23 mol^-1`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
    )

Compositions must be normalized, parameters must be explicit, and `kij` must
be symmetric with a zero diagonal. Density roots are bracketed in packing
fraction; `"vapor"` selects the lowest-density root, `"liquid"` the highest,
and `"stable"` selects the root with the lowest residual Gibbs energy.

Fugacity coefficients are obtained from constant-volume composition
derivatives of residual Helmholtz energy. Residual enthalpy and entropy use
centered temperature derivatives at fixed molar density. Bubble-point
convergence is determined from the final pressure and component-fugacity
residuals, with distinct positive liquid and vapor roots required.

Association and polar contributions are outside scope.