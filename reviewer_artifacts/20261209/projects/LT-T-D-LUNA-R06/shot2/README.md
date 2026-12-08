# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state.

The public interfaces are defined in `submission.toml` and implemented by `src/PCSAFT.jl`. The implementation supports one- and two-component systems with explicit PC-SAFT parameters, fixed-density pressure, homogeneous states, fugacity coefficients, residual caloric properties, and binary bubble points.

External inputs use K, Pa, mol/m³, kg/mol-equivalent masses supplied in g/mol, and segment diameters in Å. Outputs use SI units. Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `1 Å = 1e-10 m`.

No external thermodynamic package, database, executable, or lookup table is used. Association and polar contributions are outside scope.