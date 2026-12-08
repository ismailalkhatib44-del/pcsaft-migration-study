# YourModule

Self-contained Julia implementation of the non-associating perturbed-chain
statistical associating fluid theory (PC-SAFT) equation of state.

The implementation follows Gross and Sadowski (2001), using SI units externally:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Energy: J/mol
- Entropy: J/(mol K)
- Segment diameter `sigma_A`: Å
- Segment energy `epsilon_K`: K

The gas constant is `R = 8.31446261815324 J/(mol K)`. The Avogadro
constant used for conversion between SI density and Å⁻³ is
`6.022 × 10²³ mol⁻¹`.

Public functions:

```julia
evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

`phase` is `"stable"`, `"vapor"`, or `"liquid"`. Composition vectors are
automatically normalized after validation. `kij` may be a scalar for a pure
component or a symmetric square matrix with zero diagonal for mixtures.

The state result includes `rho_mol_m3`, `mass_density_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`. The reported residual entropy uses the fixed-density,
constant-composition convention from the Helmholtz derivative:
`Sres/R = -T(∂a_res/∂T)_(rho,x) - a_res`.

Example:

```julia
using YourModule

m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

s = evaluate_state(423.15, 8.0e6, [0.5, 0.5],
                   m, sigma, epsilon, mass, kij, "stable")
println(s.Z, " ", s.rho_mol_m3)
```

All calculations are parameterized by the supplied component data; no
compound-name lookup or external dependency is used.