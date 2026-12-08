# Julia PC-SAFT

Self-contained, standard-library-only implementation of non-associating PC-SAFT for pure fluids and binary mixtures.

External units are SI except for segment diameter, which is supplied in angstroms:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Helmholtz and enthalpy: J/mol
- Entropy: J/(mol K)
- Segment diameter: Å
- Segment energy: ε/k in K

The gas constant is `R = 8.31446261815324 J/(mol K)`. The implementation uses
`N_A = 6.02214076e23 mol⁻¹`.

The manifest is in `submission.toml`, with entry point `src/YourModule.jl`.

Example:

```julia
include("src/YourModule.jl")
using .YourModule

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij
)
```

All numerical calculations report a `converged` flag. Invalid dimensions,
compositions, and physical parameters raise `ArgumentError`.