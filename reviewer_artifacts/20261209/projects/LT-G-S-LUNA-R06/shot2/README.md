# PC-SAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. The implementation uses `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol^-1`, and `kB = R/NA`.

The exported functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.