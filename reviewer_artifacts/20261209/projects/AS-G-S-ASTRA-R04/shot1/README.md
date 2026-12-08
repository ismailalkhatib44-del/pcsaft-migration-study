PCSAFT implements non-associating Gross–Sadowski PC-SAFT for one or two components using explicit parameters and Julia standard libraries. Association and polar terms are outside scope. Julia 1.10 or later is supported.

The manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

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

All interfaces return named tuples. Temperatures are K, pressures Pa, molar densities mol/m³, molar energies J/mol, and molar entropies J/(mol K). Input `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and molar masses are g/mol. The additional `rho_mass_kg_m3` output is kg/m³. `Z` includes the ideal contribution; the supplied public interface displayed `Z - 1`.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and Julia's Float64 value of pi. Thus k = R/Avogadro's constant. Internal molecular number density is molar density times Avogadro's constant times 1e-30, in angstrom⁻³.

Inputs require consistent dimensions, positive finite component parameters, nonnegative mole fractions summing to one, and a finite symmetric interaction matrix with zero diagonal. Composition sums within 1e-10 of one are normalized to remove roundoff. Invalid inputs throw `ArgumentError`. Fixed-density evaluation accepts zero density and returns the ideal-gas limit. Packing fractions at or above the close-packing bound are rejected.

For pressure-based states, `"vapor"` selects the lowest-density mechanically stable root and `"liquid"` the highest. When only one such root exists, both labels select it. `"stable"` minimizes molar Gibbs energy among homogeneous density roots at the supplied composition; it does not perform a composition-stability test or multiphase flash. Root searches use spinodal isolation and safeguarded Newton/bisection iterations within the fluid close-packing limit.

The bubble solver enforces equal pressure and both component chemical potentials, using positive densities and normalized vapor composition. Pure saturation supplies initial estimates when available; a dimensionally consistent heuristic supplies starting pressures otherwise. Reported equilibria must have distinct, mechanically stable liquid and vapor densities and pass an independent pressure-root check. Pure composition endpoints are supported. Failure returns `converged=false` and a message. Density ratios below 1.0001 are not accepted. This is a VLE solver, not a global LLE/VLLE stability calculation.

The implementation follows the supplied Gross and Sadowski paper, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, particularly Appendix A, and the higher-precision constants in the supplied Fortran source. The inverse missing from the printed right-hand side of A.11 is included. Properties follow from one residual Helmholtz function using internal second-order forward differentiation. Independent composition derivatives at fixed total density include the direct chain-composition derivative absent from printed A.35.

The repair corrects the entropy output's reference convention. The disclosed entropy discrepancies correspond to the R*log(Z) conversion in equation A.47. The public entropy values use an ideal gas at the same temperature and density. The prior artifact returned entropy referenced to the same temperature and pressure. Both are valid thermodynamic quantities, and both are now explicitly available.

With `a = Ares/(R*T)` and `a_T` its temperature derivative at fixed density and composition:

- `Ares_J_mol = R*T*a`, relative to the ideal gas at the same T and density.
- `Z = 1 + rho*a_rho`.
- `Hres_J_mol = R*T*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = R*(-T*a_T - a)`, using the same T and density reference required by the public table.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`, using the same T and pressure reference of A.48.
- `Gres_J_mol = R*T*(a + Z - 1 - log(Z)) = R*T*sum(x .* lnphi)`.

Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`. For the required density-reference entropy, `Hres_J_mol - T*Sres_J_mol_K = Ares_J_mol + R*T*(Z - 1)`. These reference conversions apply to arbitrary valid parameters without fitted corrections or case identification. The EOS, derivatives, enthalpy, fugacity and equilibrium algorithms are unchanged by the repair.

Run the supplied checks with:

    julia --project=. test/runtests.jl

The checks include all 20 public density/Z/Helmholtz/enthalpy/entropy rows, both entropy-reference identities, independent finite-difference derivatives, component permutation, the zero-density limit, separate liquid/vapor roots, binary bubble fugacity equality, and invalid inputs.

Finalization note: `submission.toml` identifies the complete entry source `src/PCSAFT.jl`. The repair was reviewed algebraically against equations A.47–A.50 and the disclosed entropy discrepancies. Compilation and numerical tests were not executed in this tool-free attempt; the updated test file is included for the runner.