# PC-SAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol^-1`
- `kB = R/NA`

Exported functions:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation supports one- and two-component systems with explicit PC-SAFT parameters and symmetric zero-diagonal binary interaction matrices.