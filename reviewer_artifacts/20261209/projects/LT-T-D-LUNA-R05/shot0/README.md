# PCSAFTModel

A self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state for one- and two-component systems.

Only Julia standard-library functionality is used. Association, polar, and database-driven features are intentionally outside the submission scope.

## Public functions

```julia
include("src/PCSAFTModel.jl")
using .PCSAFTModel

result = evaluate_state(
    298.15,                 # temperature, K
    1.0e6,                  # pressure, Pa
    [0.5, 0.5],             # mole fractions
    [1.2414, 1.0],          # segment numbers
    [3.2992, 3.7039],       # segment diameters, Å
    [89.223, 150.030],      # epsilon/k, K
    [28.0134, 16.0425],     # molar masses, g/mol
    [0.0 0.03; 0.03 0.0],   # symmetric kij
    "stable"
)
```

`evaluate_state` returns `rho_mol_m3`, `rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

The phase argument is `"stable"`, `"vapor"`, or `"liquid"`. The latter two select the lowest- or highest-density EOS root, respectively. Stable selects the root with the lowest residual Gibbs-energy criterion.

Fixed-density pressure:

```julia
p = evaluate_pressure(
    298.15, 1000.0,
    [1.0], [1.0], [3.7039], [150.030],
    [16.0425], [0.0;;]
)
```

It returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

Binary isothermal bubble point:

```julia
b = bubble_point(
    110.0,
    [0.3, 0.7],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0]
)
```

It returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076 × 10²³ mol⁻¹`;
- the Gross–Sadowski universal coefficients;
- temperature-dependent collision diameter
  `dᵢ = σᵢ(1 - 0.12 exp(-3(εᵢ/k)/T))`;
- Lorentz diameter mixing and Berthelot energy mixing corrected by `kij`.

Residual entropy is reported using the Gross–Sadowski `P,T` convention:

`Sres/R = -T(∂ares/∂T)ρ,x + ares + log(Z)`.

Inputs are validated for positive temperature, pressure, density, segment parameters, normalized compositions, compatible dimensions, and symmetric zero-diagonal `kij`. Unsuccessful numerical calculations return `converged = false`.