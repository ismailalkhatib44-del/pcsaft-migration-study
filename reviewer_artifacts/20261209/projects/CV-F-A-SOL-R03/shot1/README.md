# ScientificPCSAFT

A self-contained Julia implementation of the original Gross–Sadowski non-associating PC-SAFT equation of state for pure fluids and mixtures. It uses only Julia Base.

External units are kelvin, pascal, mol/m³, joule/mol, and joule/(mol K). Segment diameters are supplied in angstrom. Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.

Load the module with:

    include("src/ScientificPCSAFT.jl")
    using .ScientificPCSAFT

The public interfaces are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                      epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The homogeneous-state result includes density, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag. `Sres_J_mol_K` follows the fixed-volume residual-entropy convention represented by the supplied public reference data: `Sres/R = -T(∂ãres/∂T)ρ,x - ãres`.

Inputs are checked for dimensional consistency, finite positive thermodynamic variables, valid normalized compositions, and a symmetric `kij` matrix with zero diagonal. Association and polar contributions are outside scope.

The implementation covers the Gross–Sadowski hard-chain and dispersion Helmholtz terms, analytical pressure derivative, density-root selection, constant-volume numerical chemical-potential derivatives, fixed-density temperature derivatives, and binary isothermal bubble points.