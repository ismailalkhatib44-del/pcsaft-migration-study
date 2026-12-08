# PCSAFT

Self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures.

The manifest is `submission.toml` and the entry module is
`src/PCSAFT.jl`.

## Units

Inputs and outputs use SI units: K, Pa, mol/m³, kg/m³, J/mol, and
J/(mol K). The sole exception is `sigma_A`, which is supplied in
angstrom. `epsilon_K` is epsilon divided by Boltzmann's constant in K,
and molar masses are supplied in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

Only Julia Base is required.

## Interfaces

```julia
using PCSAFT

pressure = evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)

state = evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)

bubble = bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

The phase selector for `evaluate_state` may be `"stable"`, `"vapor"`,
or `"liquid"`. State results include molar density, mass density, the
compressibility factor, residual Helmholtz energy, residual enthalpy,
residual entropy, fugacity coefficients, and a convergence flag.

Inputs are dimension-checked and compositions are sum-normalized.
Nonpositive temperatures, pressures, densities, molecular parameters,
or molar masses are rejected. The interaction matrix must be symmetric
with a zero diagonal.

The implementation contains hard-sphere, hard-chain, and dispersion
contributions. Association and polar contributions are outside scope.