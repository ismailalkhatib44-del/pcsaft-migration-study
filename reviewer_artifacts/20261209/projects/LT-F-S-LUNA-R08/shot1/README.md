# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External inputs use SI units:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m^3
- Molar mass: g/mol
- Segment diameter `sigma_A`: angstrom
- Segment energy `epsilon_K`: epsilon/k in K
- Energy outputs: J/mol and J/(mol K)

The implementation supports pure fluids and mixtures with explicit component parameters, symmetric binary-interaction matrix `kij`, homogeneous states, fixed-density pressure evaluation, and binary isothermal bubble points.

Example:

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(T, P, x, m, sigma_A, epsilon_K, M, kij, "stable")
println(s.Z, " ", s.rho_mol_m3)
```

The model uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`. Segment densities are internally converted between mol/m^3 and Å^-3. The reported compressibility factor is `Z`, not `Z - 1`.