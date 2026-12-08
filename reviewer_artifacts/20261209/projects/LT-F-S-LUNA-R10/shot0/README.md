# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

Only Julia standard-library functionality is used. External inputs use SI
units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy and enthalpy: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å
- `epsilon_K`: ε/k in K

The gas constant is `R = 8.31446261815324 J/(mol K)`, and
`N_A = 6.02214076e23 mol^-1`.

Example:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable")
p = evaluate_pressure(298.15, s.rho_mol_m3, [1.0], m, sigma, epsilon, kij)
```

For a binary isothermal bubble calculation:

```julia
b = bubble_point(298.15, [0.5, 0.5],
                 [1.0, 2.0020],
                 [3.7039, 3.6184],
                 [150.03, 208.11],
                 [16.0425, 44.0956],
                 zeros(2, 2))
```

`evaluate_state` supports `"stable"`, `"vapor"`, and `"liquid"` phase
selection. Returned state values include `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

The implementation uses the paper's hard-chain reference, temperature-
dependent Barker-Henderson diameter, universal sixth-order dispersion
series, Lorentz-Berthelot combining rules, and symmetric binary `kij`
parameters. It validates dimensions, compositions, thermodynamic inputs,
and interaction-matrix symmetry.