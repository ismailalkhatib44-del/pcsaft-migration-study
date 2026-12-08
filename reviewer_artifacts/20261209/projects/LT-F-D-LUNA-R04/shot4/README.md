# PCSAFT

Self-contained Julia 1.6 implementation of the non-associating
perturbed-chain SAFT equation of state of Gross and Sadowski.

The manifest is `submission.toml`; the implementation is
`src/PCSAFT.jl`. It provides `evaluate_state`, `evaluate_pressure`,
and `bubble_point`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
` sigma_A` is supplied in angstroms. Internally, one angstrom is
`1e-10 m` and one angstrom cubed is `1e-30 m³`.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.022e23 mol⁻¹`