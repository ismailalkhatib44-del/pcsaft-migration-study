# PCSAFT

Self-contained Julia 1.6 implementation of the non-associating
perturbed-chain SAFT equation of state of Gross and Sadowski.

The public interfaces are declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
` sigma_A` is supplied in Å. The gas constant is
`R = 8.31446261815324 J/(mol K)` and the Avogadro constant used internally
is `6.022e23 mol^-1`.