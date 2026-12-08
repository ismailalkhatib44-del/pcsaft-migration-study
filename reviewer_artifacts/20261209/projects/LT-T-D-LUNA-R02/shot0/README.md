# PCSAFT

This project provides a self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard-library functionality is used. Association and polar interaction terms are intentionally outside the supported scope.

## Required interfaces

The manifest maps the public functions as follows:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Example:

    using PCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilonK = [89.223, 150.030]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    result = evaluate_state(
        T, P, x, m, sigma, epsilonK, molar_mass, kij, "stable"
    )

The returned named tuple contains `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

For fixed density:

    result = evaluate_pressure(
        T, 3000.0, x, m, sigma, epsilonK, kij
    )

For a binary isothermal bubble point:

    result = bubble_point(
        110.0, [0.2, 0.8],
        m, sigma, epsilonK, molar_mass, kij
    )

The bubble-point result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Units and conventions

External units are:

- temperature: K;
- pressure: Pa;
- molar density: mol/m³;
- mass density: kg/m³;
- molar mass: g/mol;
- residual energies: J/mol;
- heat capacity or entropy units: J/(mol K);
- segment diameter: Å;
- segment energy parameter: ε/k in K.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.0221413e23 mol⁻¹`;
- `1 Å = 1e-10 m`.

The residual entropy returned as `Sres_J_mol_K` is the constant-density residual entropy convention represented by the supplied reference values. It satisfies:

    Hres = Ares + T*Sres + (Z - 1)*R*T

The `"vapor"` and `"liquid"` phases select the lowest- and highest-density pressure roots, respectively. `"stable"` selects the root with the lowest residual Gibbs-energy contribution among the available roots.

All input dimensions and physical constraints are checked. A failed numerical solve is reported with `converged = false` and non-finite result values.