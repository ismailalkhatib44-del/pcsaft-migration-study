# PC-SAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and
two-component systems.

The public functions are `evaluate_state`, `evaluate_pressure`, and
`bubble_point`. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms, segment energies as epsilon/k in K,
and molar masses in g/mol.

The implementation uses:

`R = 8.31446261815324 J/(mol K)`

`N_A = 6.02214076e23 mol^-1`

The source imports Julia's standard-library `LinearAlgebra` module for vector
dot products. Association and polar contributions are outside scope.

State results include both `rho_mass_kg_m3` and the contract-compatible
`mass_density_kg_m3` field, together with `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and `converged`.