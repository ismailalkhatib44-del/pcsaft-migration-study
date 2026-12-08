# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The public interfaces are declared in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External inputs use SI units: temperature in K, pressure in Pa, molar density in mol/m³, mass density in kg/m³, and energy in J/mol. Segment diameters are supplied in angstroms. Molar masses are supplied in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

Association and polar interactions are outside scope.