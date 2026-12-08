# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation of state for one or two components. It implements Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, using the supplied Table 1 constants and Appendix A equations. Association and polar contributions are outside scope.

The runtime has no package dependencies. Julia 1.9 or newer is supported.

Load from the project root with:

    include("src/PCSAFT.jl")
    using .PCSAFT

Alternatively, activate this directory and use `using PCSAFT`.

A methane/propane example is:

    m = [1.0000, 2.0020]
    sigma_A = [3.7039, 3.6184]
    epsilon_K = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(423.15, 2.0e6, x, m, sigma_A,
                           epsilon_K, mass, kij, "stable")

    pressure = evaluate_pressure(423.15, state.rho_mol_m3,
                                 x, m, sigma_A, epsilon_K, kij)

    bubble = bubble_point(150.0, [0.4, 0.6], m, sigma_A,
                          epsilon_K, mass, kij)

Always inspect `converged` before using a calculated result. Unsuccessful searches return NaN properties, `converged=false`, and an explanatory `message`. A failed bubble search does not establish that no equilibrium exists.

All external quantities use SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicit exceptions are segment diameters `sigma_A`, supplied in angstrom, and molar masses, supplied in g/mol as required by the interface. The energy parameter is epsilon/k in K. Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and k_B = R/N_A. Internal number densities use angstrom⁻³.

Parameter vectors must have matching lengths of one or two. Segment number, diameter, energy parameter, and molar mass must be finite and positive. Positive fractional segment numbers below one are allowed. Compositions must be finite, nonnegative, and have a positive sum; they are normalized on entry. `kij` must be finite, symmetric, and have zero diagonal. Dimensions and invalid inputs raise clear errors. The conventional combining rules are sigma_ij = (sigma_i + sigma_j)/2 and epsilon_ij/k = sqrt(epsilon_i/k × epsilon_j/k) × (1 − kij).

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, packing fraction, and convergence status. Zero density returns the ideal limiting values. Fixed-density calculations can represent mechanically unstable states or negative EOS pressures. Packing fractions at or above pi/(3sqrt(2)) raise a domain error.

`evaluate_state` returns the required molar density, total Z, residual Helmholtz energy, enthalpy, entropy, and `lnphi`. It also returns mass density as `rho_mass_kg_m3`, residual internal and Gibbs energies, the pressure derivative `dP_drho`, and a second entropy convention.

The required `Sres_J_mol_K` uses an ideal gas at equal temperature and density, matching the supplied public table:

    Ares = R*T*a
    Ures = -R*T^2*(∂a/∂T)_rho,x
    Hres = Ures + R*T*(Z - 1)
    Sres_TV = R*(-T*(∂a/∂T)_rho,x - a)

Appendix A.48 instead uses an ideal gas at equal temperature and pressure. That result is returned separately as `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`. Residual Gibbs energy uses the equal-temperature-and-pressure convention. Fugacity coefficients use Appendix A.32–A.33. Z includes the ideal-gas contribution; the supplied public field labelled compressibility factor displays Z − 1.

Helmholtz temperature and composition derivatives use an internal forward-mode scalar. Differentiating the full hard-chain energy also includes the derivative of its explicit composition prefactor. Composition derivatives remain independent until the chemical-potential projection is applied. Pressure uses the analytical compressibility equations, and its density derivative is differentiated analytically through those equations. Moment-ratio hard-sphere formulas and `log1p` avoid removable zero-density singularities.

Density searches use logarithmic and dense packing-fraction grids, bracketed spinodal searches, and safeguarded Newton iterations. Only roots with positive pressure slope are retained. `"vapor"` selects the least dense retained root, `"liquid"` the most dense, and `"stable"` the root of minimum molar Gibbs energy at the specified composition. If only one root is found, all three selectors return it. The stable selector compares homogeneous density branches; it does not perform a composition stability analysis or a full flash.

Binary bubble calculations solve both component fugacity equalities in logarithmic pressure and vapor composition. Liquid and vapor density branches are solved at every trial. Pure endpoints use equality of pure-fluid Gibbs energies. Initial pressures come from EOS saturation calculations; extrapolated estimates serve only as starting guesses. Returned successful phases must be mechanically stable and distinct.

Finite grids and Float64 arithmetic limit resolution of very narrow spinodal intervals, extremely small saturation pressures, and near-critical phase separation. The bubble solver rejects unresolved approaches to the equal-phase solution. It is a vapor/liquid branch solver and does not provide general liquid/liquid equilibrium or global phase stability certification.

Run the included checks from the project root with `julia --project=. -e 'using Pkg; Pkg.test()'`. Tests cover all 20 supplied public states, EOS pressure reconstruction, thermodynamic identities, an independent temperature finite difference, the zero-density limit, component permutation, pure and binary bubble equations, and invalid inputs. Public reference rows are present only in the test file.

Submission note: `submission.toml` identifies `src/PCSAFT.jl`, module `PCSAFT`, and all three entry functions. A reasoning-based review checked equations, coefficient transcription, derivative conventions, units, root selection, and failure paths. Compilation and tests were not executed in the frozen tool-free environment.