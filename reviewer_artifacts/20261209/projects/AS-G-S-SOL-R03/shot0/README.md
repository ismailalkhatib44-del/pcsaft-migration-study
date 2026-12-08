# GrossPCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) PC-SAFT equation of state for pure fluids and
binary mixtures.

The package exposes:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`epsilon_K` is epsilon/k in kelvin and `sigma_A` is in angstrom.
The gas constant is exactly `8.31446261815324 J/(mol K)`. The
Avogadro constant used for angstrom-to-SI density conversion is
`6.02214076e23 mol^-1`.

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.043]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon,
        molar_mass, kij, "stable"
    )

Compositions are normalized internally. Invalid dimensions,
nonpositive state variables, nonsymmetric interaction matrices, and
nonzero interaction-matrix diagonals raise clear errors. Density
solutions are found by bracketing all roots below the hard-sphere
close-packing limit. The stable root minimizes residual molar Gibbs
energy; explicit vapor and liquid selections choose the lowest and
highest density roots.

Residual enthalpy and entropy follow Appendix A of Gross and Sadowski.
The temperature derivative of residual Helmholtz energy is evaluated
by a centered numerical derivative at fixed molar density. Fugacity
coefficients are obtained from numerical derivatives of the extensive
residual Helmholtz energy, preserving the required constant-volume
chemical-potential definition.

The implementation contains no compound-name dispatch, fitted test
cases, external packages, or foreign-library calls.