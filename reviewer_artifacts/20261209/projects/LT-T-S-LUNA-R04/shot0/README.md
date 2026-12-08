# YourModule

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory (PC-SAFT) equation of state.

The implementation uses SI units externally:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: segment diameter in Å
- `epsilon_K`: segment energy divided by Boltzmann's constant, in K
- molar masses: g/mol

Only Julia standard-library functionality is used.

```julia
using YourModule

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
M = [28.0134]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, M, kij, "stable")
pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, M, kij)
```

For a binary isothermal bubble point:

```julia
bubble_point(
    110.0,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0],
)
```

The implementation covers hard-chain and dispersive PC-SAFT contributions.
Association, polar interactions, and association parameters are intentionally
outside the submission scope.