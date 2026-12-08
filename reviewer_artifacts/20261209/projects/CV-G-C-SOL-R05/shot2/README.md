# GrossPCSAFT

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures.

The manifest is `submission.toml`, and the entry file is
`src/GrossPCSAFT.jl`. The exported functions are:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
  molar_mass_g_mol, kij)`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/k in kelvin,
and molar masses are supplied in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- a maximum physical packing fraction of `0.7405`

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
        "stable",
    )

The homogeneous-state result includes `rho_mol_m3`,
`molar_density_mol_m3`, `mass_density_kg_m3`, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and
a convergence flag.

`Sres_J_mol_K` follows the legacy/public fixed-density residual-entropy
convention,

    Sres/R = -T * (∂ares/∂T)_rho - ares,

where `ares = Ares/(RT)`. It therefore does not add the separate
pressure-coordinate conversion term `R*ln(Z)`.

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Stable-root
selection uses the lowest residual-plus-ideal molar Gibbs criterion among
the available mechanically valid density roots. Unsuccessful density or
bubble calculations return `converged=false` with NaN-valued scalar
outputs.

The implementation follows Gross and Sadowski (2001): the
temperature-dependent segment diameters, BMCSL hard-sphere term,
hard-chain contribution, Gross–Sadowski dispersion polynomials,
Lorentz–Berthelot mixing rules, pressure, residual caloric properties,
and fugacity definitions.