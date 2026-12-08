# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski.

External units are K, Pa, mol/m^3, kg/m^3, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms and epsilon parameters as epsilon/k
in K.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

The manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`.
Invalid inputs raise `ArgumentError` or `DomainError`. Numerical failures return
`converged = false`.