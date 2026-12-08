# PC-SAFT in Julia

Self-contained Julia implementation of the non-associating PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia standard-library functionality. `LinearAlgebra` is used for matrix diagonal checks, norms, and root selection.

External units are SI:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy: J/mol
- entropy: J/(mol K)
- segment diameter: Å
- segment energy: epsilon/k in K
- molar mass: g/mol

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
MW = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, MW, kij, "stable")
pressure = evaluate_pressure(T, 1.0e3, x, m, sigma, epsilon, kij)
```

Public functions are:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Association and polar contributions are outside the scope of this project. The only additional physical constant is Avogadro's number, `6.02214076e23 mol^-1`.