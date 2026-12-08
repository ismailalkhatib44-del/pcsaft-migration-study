# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Daniel Cordier's supplied Titan implementation and Gross and Sadowski (2001), DOI 10.1021/ie0003887. Only Julia's LinearAlgebra standard library is required.

Start Julia with `julia --project=.` and load `using TitanPCSAFT`. No parameter database, network connection, installation of external packages, or Fortran executable is needed.

An explicit N2/CH4 example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(110.0, 5e5, x, m, sigma, epsilon,
                           masses, kij, "liquid")
    pressure = evaluate_pressure(110.0, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Check `converged` before using a result. Invalid inputs throw ArgumentError or DomainError. Failed iterative calculations return `converged=false`, NaN properties, and an explanatory message.

All component vectors have the same order. Compositions must sum to one within 1e-10; rounding-level deviations are normalized. Segment numbers and diameters are positive, energies are nonnegative, and molar masses are positive. The interaction matrix must be symmetric with zero diagonal.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Inputs `sigma_A` and `molar_mass_g_mol` use angstroms and g/mol respectively. Constants are R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 mol^-1, and kB = R/NA. One angstrom equals 1e-10 m.

`Z` is the complete compressibility factor, including the ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy at the specified temperature and density. `Hres_J_mol` follows Gross equation A.46, with the temperature derivative taken at fixed density.

The supplied public entropy values use the residual entropy relative to an ideal gas at the same temperature and density. This is returned as `Sres_J_mol_K`. The additional `Sres_PT_J_mol_K` is relative to an ideal gas at the same temperature and pressure:

    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)

The latter satisfies `Gres = Hres - T*Sres_PT`. Fugacity coefficients follow `lnphi_i = mu_res_over_RT_i - log(Z)`.

Density inversion partitions the EOS at spinodals and brackets mechanically stable roots below the close-packing limit. `"vapor"` chooses the lowest density root; `"liquid"` chooses the highest. `"stable"` minimizes homogeneous Gibbs energy at the supplied composition. It does not perform a mixture phase-split stability analysis.

Bubble calculations solve pressure and chemical-potential equality simultaneously, then verify the liquid and vapor density branches. Pure endpoints are supported. A density ratio above 1.001 is required to distinguish coexistence from a homogeneous solution; unresolved near-critical or supercritical cases return failure.

The Helmholtz model retains the universal coefficients, temperature-dependent segment diameters, hard-chain term, and dispersion mixing rules. Elementary forward differentiation supplies temperature and composition derivatives, including the chain-composition term omitted in the printed equation A.35. Association, polar terms, empirical solid heat capacities, and the legacy fitted ideal-gas heat-capacity routines are outside this project's scope.

Run the supplied checks with `julia --project=. test/runtests.jl`. They cover all 20 public density/caloric rows, six fugacity rows, all nine disclosed bubble points, thermodynamic identities, dilute limits, invalid inputs, and component-order invariance. Run `julia --project=. examples/titan.jl` for a small example.

Submission note: `submission.toml` identifies `src/TitanPCSAFT.jl` and module `TitanPCSAFT`. A reasoning-based review checked Julia dispatch, SI conversion, coefficient indexing, root selection, composition derivatives, caloric conventions, and rejection of homogeneous bubble solutions. Compilation and tests were not executed because this delivery used the frozen tool-free envelope.