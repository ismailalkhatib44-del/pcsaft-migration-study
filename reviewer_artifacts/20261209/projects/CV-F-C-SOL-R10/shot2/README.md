# PCSAFT.jl

A self-contained Julia implementation of the original Gross-Sadowski non-associating PC-SAFT equation of state for pure fluids and binary mixtures.

Only Julia Base is used. External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). `sigma_A` is supplied in angstrom. Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

The manifest exposes `evaluate_state`, `evaluate_pressure`, and `bubble_point`. State results include molar and mass density, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy at the specified density and temperature, fugacity coefficients, and a convergence flag.

Density roots are searched below the physical maximum packing fraction. Invalid dimensions, nonpositive thermodynamic variables, invalid compositions, and invalid interaction matrices raise clear errors.

Run `PCSAFT.selfcheck()` for a methane reference-state check covering density, compressibility, residual Helmholtz energy, and residual entropy.