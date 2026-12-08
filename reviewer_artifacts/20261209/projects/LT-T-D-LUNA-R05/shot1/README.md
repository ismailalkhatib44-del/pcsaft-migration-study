# PCSAFTModel

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems.

The public entry points are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å.

The implementation uses the Gross–Sadowski universal coefficients, temperature-dependent collision diameters, Lorentz diameter mixing, and Berthelot energy mixing with symmetric `kij`.

Residual entropy is reported in the fixed-density residual convention used by the supplied reference values:

`Sres/R = -T (∂ares/∂T)rho,x - ares`.

Only Julia standard-library functionality is required.