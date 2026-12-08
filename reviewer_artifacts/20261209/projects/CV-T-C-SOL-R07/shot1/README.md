# PCSAFTTitan

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures. It uses only
Julia Base and accepts explicit component parameters.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom and `epsilon_K` as ε/kB in kelvin.
Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`.

Load the module:

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

The manifest exposes:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid dimensions,
compositions, temperatures, pressures, or interaction matrices raise clear
errors. Numerical failures return `converged=false`.

Residual entropy is reported on the fixed-density Helmholtz convention,
`Sres/R = -T(∂ãres/∂T)ρ,x - ãres`, matching the supplied reference fields.