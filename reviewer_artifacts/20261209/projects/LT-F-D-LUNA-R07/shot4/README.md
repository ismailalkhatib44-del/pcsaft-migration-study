# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001).

Inputs use SI units except `sigma_A`, which is supplied in angstroms.
`epsilon_K` is supplied as epsilon divided by Boltzmann's constant in kelvin.
Returned energies are J/mol, entropy is J/(mol K), and mass density is kg/m³.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å³ = 1e-30 m³`

The implementation provides:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Only Julia standard-library functionality is used. Residual entropy is reported
for specified density and temperature, consistent with the Helmholtz derivative
used for residual enthalpy.