# TitanPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

Public functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`. External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom and segment energies as epsilon/k in kelvin.

The implementation uses `R = 8.31446261815324 J/(mol K)`, Avogadro's constant `6.02214076e23 mol^-1`, and `1 angstrom = 1e-10 m`.

The number-density conversion uses
`rho_number_A^-3 = rho_mol_m^-3 * Avogadro * 1e-30`.

The residual entropy follows the fixed-density convention:
`Sres = (Hres - Ares)/T - R*(Z - 1)`.

Association, polar contributions, compound-name databases, and external packages are outside scope.