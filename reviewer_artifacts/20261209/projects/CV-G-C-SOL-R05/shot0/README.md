# GrossPCSAFT

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and binary
mixtures using explicit component parameters.

The manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`. The exported API consists of:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij)`

All external units are SI except `sigma_A`, which is in angstrom. Segment
energies are supplied as `epsilon_K = epsilon/k` in kelvin. Molar masses are
in g/mol as required by the interface. They are validated but do not enter
the molar PC-SAFT equations.

The constants are `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`. Density roots are restricted
to packing fractions below 0.7405.

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.0425]
    x = [1.0]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

For a binary bubble point, provide two entries in each parameter vector and
a symmetric 2×2 `kij` matrix:

    result = bubble_point(
        300.0, [0.4, 0.6],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        [0.0 0.0; 0.0 0.0]
    )

`phase` may be `"vapor"`, `"liquid"`, or `"stable"`. The stable selection
uses the lowest molar Gibbs energy among mechanically available density
roots. Failed density or bubble calculations return `converged=false` and
NaN-valued scalar outputs.

The implementation was self-reviewed against the paper’s Appendix A:
temperature-dependent diameters, BMCSL hard-sphere contribution, chain
term, Gross–Sadowski dispersion polynomials, Lorentz–Berthelot mixing,
pressure, residual caloric properties, and fugacity definitions. Fixed-
density/state pressure consistency and normalization of mixture and bubble
compositions are checked by the implementation.