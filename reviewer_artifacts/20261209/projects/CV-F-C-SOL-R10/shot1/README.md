# PCSAFT.jl

A self-contained Julia implementation of the original Gross-Sadowski non-associating PC-SAFT equation of state. It supports pure fluids and binary mixtures with explicit component parameters and symmetric binary interaction parameters.

The project uses only Julia Base. External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

The manifest exposes `evaluate_state`, `evaluate_pressure`, and `bubble_point`. Homogeneous-state results include molar density, mass density under both `rho_mass_kg_m3` and `mass_density_kg_m3`, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

Density roots are searched strictly below the physical maximum packing fraction, avoiding evaluation of the excluded endpoint. Invalid dimensions, nonpositive thermodynamic variables, invalid compositions, and invalid interaction matrices raise clear errors.

Run `PCSAFT.selfcheck()` for a methane reference-state check.