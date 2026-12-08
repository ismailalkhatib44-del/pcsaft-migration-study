# PCSAFTModern

A dependency-free Julia implementation of the non-associating
Gross–Sadowski (2001) PC-SAFT equation of state for pure fluids and binary
mixtures.

The public API is declared in `submission.toml`. Inputs use K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K), except `sigma_A`, which is supplied in
angstrom, and molar mass, which is supplied in g/mol. `epsilon_K` is
epsilon divided by Boltzmann's constant in K.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- the Gross–Sadowski universal dispersion coefficients
- the temperature-dependent Barker–Henderson segment diameter
- BMCSL hard-sphere and hard-chain reference contributions
- Lorentz–Berthelot combining rules with symmetric `kij`

Example:

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern

x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
molar_mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon,
    molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, state.rho_mol_m3,
    x, m, sigma, epsilon, kij
)
```

For an isothermal binary bubble point:

```julia
result = bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`.
`evaluate_state` returns both `rho_mol_m3` and the equivalent
`molar_density_mol_m3` key, along with `mass_density_kg_m3`, `Z`, residual
molar properties, fugacity coefficients, and a convergence flag.

The residual entropy uses the fixed-volume Helmholtz derivative convention
represented by the supplied reference results. Invalid dimensions,
nonpositive thermodynamic inputs, invalid compositions, and inconsistent
interaction matrices are rejected explicitly. Numerical failures return
`converged=false` with nonfinite result fields.