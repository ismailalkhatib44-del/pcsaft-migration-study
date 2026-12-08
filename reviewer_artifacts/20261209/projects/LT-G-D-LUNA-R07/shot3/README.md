# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state.

Public inputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment
diameters are supplied in Å. The implementation uses

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076e23 mol⁻¹`;
- `1 m³ = 10³⁰ Å³`.

The exported interfaces are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. The returned compressibility factor is `Z`, not `Z - 1`.
Association, polar, and multipole contributions are outside scope.