# PCSAFTModern

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The public API is:

- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

All external units are SI except `sigma_A`, which is in angstrom, and the explicit molar-mass input, which is in g/mol. `epsilon_K` is epsilon divided by Boltzmann's constant and is therefore in kelvin. The implementation uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.

`phase` is `"stable"`, `"vapor"`, or `"liquid"`. Vapor and liquid requests select the lowest- and highest-density roots, respectively. Stable requests select the root with the lowest molar Gibbs energy. Compositions are sum-normalized internally.

Example:

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
x = [1.0]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)
```

For a binary bubble point, pass two explicit component parameter sets and a symmetric 2 by 2 `kij` matrix. The returned vapor composition is normalized.

The residual Helmholtz energy follows Gross and Sadowski (2001). Pressure is evaluated from its analytic density derivative. Fugacity coefficients use the thermodynamic derivative of total residual Helmholtz energy at fixed volume. Residual enthalpy uses the fixed-density temperature derivative and the compressibility departure. The reported residual entropy follows the fixed-density Helmholtz residual convention represented by the supplied reference values. Density roots are bracketed over the physical packing-fraction range rather than relying on a single Newton starting point.

The submission manifest is `submission.toml`, and the loadable entry file is `src/PCSAFTModern.jl`. The implementation is parameterized and contains no compound-name or test-case dispatch.