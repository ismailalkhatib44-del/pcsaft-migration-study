# PC-SAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and
two-component systems.

Public interfaces:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms, segment energies as epsilon/k in K,
and molar masses in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å³ = 1e-30 m³`

The implementation uses only Julia language features and no external packages.
Association and polar contributions are outside scope.

State results include both `rho_mol_m3` and `molar_density_mol_m3`, mass density,
`Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, and `converged`.