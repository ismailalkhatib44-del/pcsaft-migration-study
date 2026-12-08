# PCSAFT.jl

A self-contained Julia implementation of the original non-associating Gross-Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia standard-library functionality. `LinearAlgebra` is declared explicitly for dot products and matrix validation.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- segment diameter `sigma_A`: angstrom
- energy parameter `epsilon_K`: epsilon/k in K
- molar mass: g/mol

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

The submission manifest exposes:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

The phase selector for `evaluate_state` is `"stable"`, `"vapor"`, or `"liquid"`.

Results include convergence flags and pressure or fugacity residual information where applicable. Compositions are normalized after validation. Invalid dimensions, nonpositive thermodynamic inputs, invalid component parameters, and nonsymmetric or nonzero-diagonal `kij` matrices are rejected clearly.

The bubble solver uses phase-specific density roots, successive-substitution vapor compositions, logarithmic pressure bracketing, and adaptive refinement when a coarse pressure step crosses the vapor-root limit. This preserves the physical two-phase root for bubble points close to a vapor spinodal.

The equations and universal dispersion coefficients follow Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244-1260, including the inverse correction to equation A.11 noted in the supplied reference implementation.