# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state described by Gross and Sadowski.

External units are K, Pa, mol/m^3, kg/m^3, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms and energy parameters as epsilon/k
in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å = 1e-10 m`

The submission manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`. Invalid inputs raise `ArgumentError`; numerical failures are
reported with `converged = false`.