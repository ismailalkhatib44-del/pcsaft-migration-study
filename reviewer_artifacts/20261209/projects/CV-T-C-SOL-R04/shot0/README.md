# PCSAFTModern

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. Only Julia standard functionality is used.

The public API is declared in `submission.toml`:

- `evaluate_state`: density, compressibility, residual Helmholtz energy,
  residual enthalpy, residual entropy, and fugacity coefficients at fixed
  temperature and pressure.
- `evaluate_pressure`: pressure and residual Helmholtz energy at fixed
  temperature and molar density.
- `bubble_point`: isothermal binary bubble pressure and equilibrium vapor
  composition.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom and molar masses in g/mol. The
implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `6.02214076e23 mol^-1`.

Example:

    using PCSAFTModern

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    fixed_rho = evaluate_pressure(
        298.15, 800.0, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
    )

The density solver scans the physical packing-fraction interval and
brackets every detected pressure root. Vapor and liquid requests select
the lowest- and highest-density roots. A stable request compares the
residual Gibbs energies of the mechanically stable outer roots.

Residual entropy is reported relative to the ideal gas at the same
temperature and density:

    Sres/R = -(ares + T * (partial ares / partial T)_rho,x)

Residual enthalpy follows:

    Hres/(RT) = -T * (partial ares / partial T)_rho,x + Z - 1

Input dimensions, compositions, positivity, and `kij` symmetry are
validated. Numerical failures are returned with `converged = false`.
The equations and constants were reviewed against Appendix A and Table 1
of Gross and Sadowski (2001), the supplied Titan implementation, and the
provided pure-fluid and mixture reference-state conventions.