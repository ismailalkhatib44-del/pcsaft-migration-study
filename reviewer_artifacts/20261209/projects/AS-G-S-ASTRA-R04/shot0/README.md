PCSAFT is a self-contained Julia implementation of the non-associating Gross–Sadowski equation of state for one or two components. It uses explicit component parameters and Julia standard libraries. Association and polar contributions are outside its scope.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`. Julia 1.10 or later is supported.

From the project directory, run `julia --project=.` and enter:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    state = evaluate_state(350.0, 2.0e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    @assert state.converged
    pressure = evaluate_pressure(350.0, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

A binary bubble-point example is:

    bubble = bubble_point(
        350.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    else
        println(bubble.message)
    end

All interfaces return named tuples. Temperatures are K, pressures Pa, molar densities mol/m³, molar energies J/mol, and molar entropy J/(mol K). Input `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and input molar masses are g/mol. The additional state output `rho_mass_kg_m3` is kg/m³. `Z` includes the ideal contribution; the supplied public interface displayed `Z - 1`.

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and Julia's Float64 value of pi. Thus k = R/Avogadro's constant. Internal molecular number density is molar density times Avogadro's constant times 1e-30, in angstrom⁻³.

Inputs must have consistent lengths, positive finite component parameters, nonnegative mole fractions summing to one, and a finite symmetric interaction matrix with zero diagonal. Composition sums within 1e-10 of one are normalized to remove roundoff. Invalid inputs throw `ArgumentError`. Fixed-density evaluation accepts zero density and returns the ideal-gas limit. Packing fractions at or above the close-packing bound are rejected.

For pressure-based states, `"vapor"` selects the lowest-density mechanically stable root and `"liquid"` the highest. When only one such root exists, both labels select it. `"stable"` minimizes the molar Gibbs energy among homogeneous density roots at the supplied composition; it does not perform a composition-stability test or a multiphase flash. Root searches are bounded by the fluid close-packing limit and use spinodal isolation followed by safeguarded Newton/bisection iterations.

The bubble solver enforces equal pressure and both component chemical potentials, using positive densities and normalized vapor composition. It uses pure saturation where available to initialize a multistart, damped Newton calculation. A dimensionally consistent heuristic supplies starting pressures for components without pure saturation; it does not determine reported equilibrium results. Converged candidates must have distinct, mechanically stable liquid and vapor densities and pass an independent pressure-root check. Pure composition endpoints are supported. Failure is reported with `converged=false` and a message. Near-critical pairs with a density ratio below 1.0001 are deliberately not accepted. The bubble solver is a VLE solver, not a global LLE/VLLE stability calculation.

The scientific implementation follows the supplied Gross and Sadowski paper, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, especially Appendix A, together with the higher-precision constants in the supplied Gross Fortran source. The inverse missing from the printed right-hand side of A.11 is included. Thermodynamic properties come from one residual Helmholtz function through an internal second-order forward differentiation implementation. Composition derivatives are taken independently at fixed total density before applying the chemical-potential normalization term. This includes the direct chain-composition derivative absent from the printed A.35.

With a = Ares/(RT), the conventions are:

- Ares uses the ideal gas at the same temperature and density.
- Z = 1 + rho times the density derivative of a.
- Hres/(RT) = -T times the temperature derivative of a + Z - 1.
- Sres/R = -T times the temperature derivative of a - a + log(Z).
- Gres/(RT) = a + Z - 1 - log(Z) = sum(x .* lnphi).

Temperature derivatives hold density and composition fixed. Hres, Sres and Gres use the ideal gas at the same temperature and pressure.

The frozen public entropy column is inconsistent with these identities and the supplied paper/source. For example, PUB-03 lists Ares = -46.8815 J/mol, Hres = -163.74 J/mol, Z = 0.9813, and T = 298.15 K. Equations A.48–A.50 imply approximately -0.3934 J/(mol K), whereas that table lists -0.2367. This project preserves the paper's thermodynamically consistent entropy definition; it does not fit an extra entropy correction to the public rows.

Run the supplied checks with:

    julia --project=. test/runtests.jl

They cover all 20 public density/Z/Helmholtz/enthalpy rows, thermodynamic identities, independent finite-difference checks of density/temperature/mole-number derivatives, component permutation, the zero-density limit, separate liquid/vapor roots, binary bubble fugacity equality, and invalid inputs.

Finalization note: the manifest and complete entry source are included above. Reasoning-based self-review checked coefficient transcription, density conversion, the A.11 inverse, derivative constraints, dilute-limit expressions, residual-property references, convergence criteria, and bounded iteration paths. Compilation and numerical tests were not executed in this tool-free attempt; the test file is provided for the runner.