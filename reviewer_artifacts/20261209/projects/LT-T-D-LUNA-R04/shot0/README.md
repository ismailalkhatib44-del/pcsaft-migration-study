# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Only Julia standard-library functionality is used. Compound databases, association terms, polar terms, and external thermodynamic packages are intentionally not used.

## Public functions

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15,                         # temperature, K
    1.0e6,                          # pressure, Pa
    [1.0],                          # mole fractions
    [1.2414],                       # segment numbers
    [3.2992],                       # segment diameters, Å
    [89.223],                       # epsilon/k, K
    [28.0134],                     # molar masses, g/mol
    zeros(1, 1),                    # symmetric kij matrix
    "stable"
)

pressure = evaluate_pressure(
    298.15,
    404.64,
    [1.0],
    [1.2414],
    [3.2992],
    [89.223],
    zeros(1, 1)
)

bubble = bubble_point(
    110.0,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.03 0.03; 0.03 0.0]
)
```

## Interfaces

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

Returns:

- `rho_mol_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi`
- `phi`
- `converged`

The phase string is `"stable"`, `"vapor"`, or `"liquid"`.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Returns pressure, compressibility factor, residual Helmholtz energy, and convergence status.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Requires a binary interior liquid composition and returns pressure, normalized vapor composition, both phase molar densities, and convergence status.

## Conventions

External units are K, Pa, mol/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å. The gas constant is

`R = 8.31446261815324 J/(mol K)`.

The implementation uses `N_A = 6.02214076e23 mol⁻¹` and `1 Å = 1e-10 m` internally. PC-SAFT number density is represented internally in molecules/Å³.

The returned compressibility factor is `Z`, rather than the `Z - 1` display convention used by the supplied EgiChem reference table.

Residual entropy follows the thermodynamic convention

`Sres/R = -T (∂ares/∂T)rho,x - ares + log(Z)`

where `ares` is the reduced molar residual Helmholtz energy.

Inputs are validated for dimensions, positivity, finite values, normalized compositions, and symmetric zero-diagonal `kij`. Solver failures are reported with `converged = false`.