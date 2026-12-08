# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state using only Julia Base functionality.

Supported interfaces are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. External units are K, Pa, mol/m³, kg/m³, J/mol, and
J/(mol K). Segment diameters are supplied in Angstrom.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076e23 mol⁻¹`;
- `1 m³ = 1e30 Å³`.

The returned compressibility factor is `Z`, not `Z - 1`. Association,
polar, and multipole contributions are outside scope. The implementation
supports one- and two-component systems with explicit parameters and
symmetric zero-diagonal `kij`.

Example:

```julia
using PCSAFT

state = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```