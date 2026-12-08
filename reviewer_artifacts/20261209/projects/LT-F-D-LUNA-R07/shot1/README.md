# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

Inputs use SI units except `sigma_A` in angstroms and `epsilon_K` in kelvin.
Returned energies are J/mol, entropy is J/(mol K), and mass density is kg/m³.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

The implementation provides `evaluate_state`, `evaluate_pressure`, and
`bubble_point`, using only Julia standard-library functionality.