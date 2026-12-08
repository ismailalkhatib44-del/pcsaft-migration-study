# PCSAFT

Standard-library-only Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The manifest is in `submission.toml`, and the entry module is `src/PCSAFT.jl`.

Public functions:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15, 2.0e6,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0],
    "stable"
)

pressure = evaluate_pressure(
    298.15, 822.09,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [0.0 0.03; 0.03 0.0]
)

bubble = bubble_point(
    298.15,
    [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0]
)
```

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, and segment energies are supplied as ε/k in K.

Constants:

```text
R  = 8.31446261815324 J/(mol K)
NA = 6.02214076e23 mol^-1
```

The implementation supports one- and two-component non-associating systems with symmetric binary interaction parameters. Association and polar contributions are outside scope.