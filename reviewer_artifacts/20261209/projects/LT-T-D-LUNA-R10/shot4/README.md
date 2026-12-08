# PC-SAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and
two-component systems.

The manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`.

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

The implementation supports non-associating PC-SAFT only. Invalid dimensions,
compositions, temperatures, pressures, and interaction matrices are rejected.
Unsuccessful numerical calculations return `converged = false`.

Residual entropy is reported in the fixed-density convention
`Sres = R * (-T * ∂ãres/∂T - ãres)`, consistent with the public reference
state values.