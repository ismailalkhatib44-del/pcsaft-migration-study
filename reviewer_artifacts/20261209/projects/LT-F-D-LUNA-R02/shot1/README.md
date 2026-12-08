# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski perturbed-chain SAFT equation of state.

Only Julia standard-library functionality is used. External inputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar mass: g/mol
- segment diameter `sigma_A`: Å
- segment energy `epsilon_K`: ε/k in K
- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`, following the supplied paper convention

The implementation supports one- and two-component systems, including symmetric binary `kij`.

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e7
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
M = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

s = evaluate_state(T, P, x, m, sigma_A, epsilon_K, M, kij, "stable")
s.rho_mol_m3
s.Z
s.lnphi
s.converged
```

Fixed-density pressure:

```julia
r = evaluate_pressure(T, 1000.0, x, m, sigma_A, epsilon_K, kij)
r.P_Pa
r.Z
```

Binary bubble point:

```julia
b = bubble_point(
    298.15, [0.5, 0.5], m, sigma_A, epsilon_K, M, kij
)
b.P_Pa
b.y_vapor
b.rho_liquid_mol_m3
b.rho_vapor_mol_m3
b.converged
```

Association and polar interaction terms are intentionally outside the model scope. Input validation rejects invalid dimensions, nonpositive parameters, invalid compositions, nonsymmetric `kij`, and densities above the hard-sphere packing limit.