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
The gas constant is `8.31446261815324 J/(mol K)`. The Avogadro
constant is `6.02214076e23 mol^-1`.

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable"
    )

The state result contains molar density, mass density, compressibility
factor, residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, and a convergence flag.

Compositions are normalized internally. Invalid dimensions,
nonpositive state variables, nonsymmetric interaction matrices, and
nonzero interaction-matrix diagonals raise clear errors. Density roots
are bracketed below the hard-sphere close-packing limit. Stable-root
selection minimizes residual molar Gibbs energy, while explicit vapor
and liquid selections choose the lowest and highest density roots.

Residual enthalpy is calculated from the fixed-density temperature
derivative of reduced residual Helmholtz energy and the residual
compressibility contribution. `Sres_J_mol_K` uses the fixed-volume
residual entropy convention represented by the supplied reference
results:

    Sres/R = -T * (d ares/dT)_rho - ares

The implementation uses only Julia Base and contains no compound-name
dispatch, external thermodynamic packages, foreign libraries, or
case-specific values.