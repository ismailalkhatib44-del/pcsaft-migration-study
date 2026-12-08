# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External units are SI except for `sigma_A`, which is supplied in angstroms:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- segment diameter: angstrom
- segment energy parameter: epsilon/k in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the paper's `N_A = 6.022e23 mol⁻¹`. Association and polar contributions are outside scope.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = [0.0;;]

state = evaluate_state(T, P, x, m, sigma, epsilon_K, M, kij, "stable")
pressure = evaluate_pressure(T, 1000.0, x, m, sigma, epsilon_K, kij)
```