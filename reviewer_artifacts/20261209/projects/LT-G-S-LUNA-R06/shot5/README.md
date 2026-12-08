# PC-SAFT

Self-contained Julia implementation of non-associating Perturbed-Chain SAFT for one- and two-component systems.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `NA = 6.02214076e23 mol⁻¹`
- `kB = R / NA`

Exported functions:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The implementation uses the Gross–Sadowski PC-SAFT equations, including temperature-dependent segment diameters, hard-chain and dispersion contributions, fugacity coefficients, and residual caloric properties.