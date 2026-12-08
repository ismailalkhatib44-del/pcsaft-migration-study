PCSAFT is a self-contained Julia implementation of the non-associating Gross–Sadowski (2001) equation of state for one or two components. It uses explicit component parameters and Julia standard libraries only. Association and polar contributions are outside its scope.

Load the package with `julia --project=.` and `using PCSAFT`. Alternatively, use `include("src/PCSAFT.jl"); using .PCSAFT`. No dependency installation is required for the implementation.

Example:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, [0.5, 0.5],
        m, sigma_A, epsilon_K, mass_g_mol, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, [0.5, 0.5],
        m, sigma_A, epsilon_K, kij)

    bubble = bubble_point(
        110.0, [0.2, 0.8],
        m, sigma_A, epsilon_K, mass_g_mol, kij)

    @assert state.converged
    @assert pressure.converged
    @assert bubble.converged
    println(state)
    println(bubble)

Externally, temperatures are K, pressures Pa, molar densities mol/m3, mass densities kg/m3, energies J/mol, and entropies J/(mol K). Segment diameter input `sigma_A` is angstrom, segment energy input `epsilon_K` is epsilon/k in K, and input molar mass is g/mol. The constants are `R = 8.31446261815324 J/(mol K)` and `AVOGADRO = 6.02214076e23 mol^-1`; number density in angstrom^-3 is molar density times `AVOGADRO * 1e-30`. This is equivalent to using k = R/AVOGADRO.

All parameter vectors share the composition order. Finite nonnegative compositions with a positive sum are normalized. Segment numbers, diameters, and molar masses must be positive; segment energies may be zero for the hard-chain limit. `kij` must be finite, symmetric, and have zero diagonal. Dimension errors, invalid inputs, and densities beyond closest packing raise clear errors.

`evaluate_state` returns the required density, Z, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and convergence flag. It also returns mass density, residual Gibbs energy, pressure residual, and a message. Z includes the ideal contribution.

The entropy convention follows the supplied public caloric table:

- `Ares_J_mol = R*T*a`, where a is reduced residual Helmholtz energy.
- `Hres_J_mol = R*T*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`, relative to the ideal gas at the same T and density.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`, relative to the ideal gas at the same T and pressure.
- `Gres_J_mol = R*T*(a + Z - 1 - log(Z))`.
- `lnphi` uses independent composition derivatives and the chemical-potential relation in Appendix A.32–A.33.

Temperature derivatives hold molar density and composition fixed. Diameters, density moments, and both dispersion energy sums are differentiated. Independent composition derivatives include the direct derivative of the chain connectivity sum.

Pressure roots are bracketed on intervals partitioned at numerically refined pressure extrema. Decreasing intervals are excluded. `"vapor"` selects the lowest density root and `"liquid"` the highest; when only one mechanically stable root exists, both names select it. `"stable"` chooses the smallest homogeneous Gibbs energy among the roots at the requested composition. This selection does not perform a composition stability analysis or a two-phase flash.

`evaluate_pressure` accepts zero density and returns the ideal dilute limit exactly. A negative calculated pressure at a valid fixed density is an EOS evaluation and may indicate a metastable or unstable state; it is not converted into a positive pressure.

`bubble_point` solves both component fugacity equalities in log pressure and vapor composition coordinates. Each residual evaluation independently solves the liquid and vapor pressure roots. Damped Newton iterations, successive-substitution fallback, and multiple parameter-based starts are used. Pure EOS saturation calculations supply initial estimates when available. Initial estimates never determine the returned thermodynamic values. Endpoint compositions use pure saturation. Successful results require distinct positive liquid and vapor densities, normalized vapor composition, pressure closure, and fugacity closure.

Check `converged` before using calculated results. Unsuccessful state or bubble calculations return NaN fields and a message. The finite density search and multiple starts do not guarantee discovery of every equilibrium for extreme parameters or extremely narrow critical regions. A bubble calculation without a distinct equilibrium returns `converged=false`.

The scientific implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887: Table 1 and Appendix A. The hard-sphere Helmholtz expression is evaluated through ratios of diameter moments, removing its apparent zero-density singularities. Pressure is calculated from the Appendix A density derivatives; caloric and fugacity derivatives use a small internal forward differentiation type. The library contains no compound-name lookup or public-case identifiers.

Run the supplied checks with:

    julia --project=. test/runtests.jl

The test file contains the 20 public homogeneous reference states, six fugacity examples, nine bubble examples, thermodynamic identities, independent pressure/Helmholtz derivative consistency checks, dilution checks, composition normalization, and invalid-input checks.

The manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`. A reasoning-based review checked equation coefficients, SI conversions, the public entropy convention, independent composition derivatives, pressure branch selection, and equilibrium residual criteria. No tools were used in this frozen attempt; compilation and numerical tests were not executed.