# PC-SAFT in Julia

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The public API is declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI, except `sigma_A`, which is supplied in angstroms. The implementation uses the Gross–Sadowski PC-SAFT equations, temperature-dependent collision diameters, Lorentz–Berthelot combining rules, and symmetric binary interaction parameters.

The constants used are:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`

Example:

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
mass = [28.0134]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
```

Returned state properties are residual quantities:

- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`

The state result also includes `rho_mol_m3`, `rho_kg_m3`, `Z`, `lnphi`, `phi`, and `converged`.