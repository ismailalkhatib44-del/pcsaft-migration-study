PCSAFT is a self-contained Julia implementation of the supplied Gross–Sadowski non-associating equation of state for one or two components. It uses explicit parameters and Julia standard libraries.

From the project directory, run:

    julia --project=. examples/basic.jl
    julia --project=. test/runtests.jl

Load the package with `using PCSAFT`. The runner can alternatively include `src/PCSAFT.jl` and use the resulting `PCSAFT` module.

The required calls are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, "stable")

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

All component vectors follow the same order. Mole fractions must be nonnegative and sum to one within 1e-8; roundoff is normalized. Component parameters and molar masses must be finite and positive. Fractional segment numbers below one are supported. The interaction matrix must be finite, symmetric, and have zero diagonal. Inputs are copied.

Temperature is K, pressure Pa, density mol/m3, molar mass g/mol, and sigma_A angstrom. Energy parameters are epsilon/k in K. Returned mass density is kg/m3, energies J/mol, and entropy J/(mol K). Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and k_B = R/Avogadro. Internal molecular number density is in angstrom^-3.

`Z` is the full compressibility factor, including the ideal contribution. The public reference's displayed “compressibility factor” is Z minus one.

`Ares_J_mol` is the residual Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` is the residual enthalpy. To reproduce the supplied public table, `Sres_J_mol_K` uses the ideal-gas entropy at the same temperature and density:

    Ares/(RT) = a
    Hres/(RT) = -T*(da/dT)_rho,x + Z - 1
    Sres/R = -T*(da/dT)_rho,x - a

The additional `Sres_PT_J_mol_K` uses the same-temperature, same-pressure ideal-gas reference of Appendix A.48. It equals `Sres_J_mol_K + R*log(Z)`. `Gres_J_mol` uses this pressure reference and satisfies both Hres minus T*Sres_PT and RT times the composition-weighted sum of log fugacity coefficients. Fugacity coefficients use the conventional temperature/pressure reference.

Homogeneous states return density, Z, residual energies, both entropy conventions, phi, lnphi, mass density, pressure residual, density roots, and `converged`. `"vapor"` selects the lowest mechanically stable density; `"liquid"` selects the highest. If only one root exists, both select it. `"stable"` selects minimum Gibbs energy among the mechanically stable homogeneous density roots at the specified composition. This selection does not perform a mixture flash or a global composition-stability calculation.

Fixed-density evaluation returns pressure, Z, residual Helmholtz energy, packing fraction, pressure derivative, mechanical stability, and `converged`. Zero density returns the ideal limit. Negative pressures and mechanically unstable points are legitimate fixed-density EOS evaluations. Densities at or above segment close packing are rejected.

Bubble calculations solve equality of phase pressures and both component fugacities using logarithmic densities and vapor composition odds. Initial estimates come from liquid chemical potentials at several densities, without compound-name correlations or reference-result lookups. Successful results contain normalized vapor composition, distinct positive phase densities, equilibrium residuals, and `converged=true`. Endpoint compositions use pure-component saturation. Supercritical conditions or unsuccessful bounded searches return `converged=false` with a message and NaN outputs. Always inspect `converged`.

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Fortran routines. It retains the full precision dispersion coefficients, Lorentz–Berthelot combining rules, and the corrected reciprocal in equation A.11. Association and polar contributions are outside scope.

The Helmholtz kernel is algebraically rearranged to remain finite at zero density. Internal forward differentiation supplies temperature and unconstrained composition derivatives, including the direct composition derivative of the chain term. Pressure derivatives are obtained by differentiating the analytic compressibility equations. Density calculations partition isotherms at detected spinodals and use safeguarded Newton iterations on increasing branches. Searches and iterations are bounded; extremely narrow critical regions may require finer numerical resolution and can produce an explicit unsuccessful result.

The project contains the 20 supplied density/caloric checks, six fugacity checks, nine binary bubble checks, thermodynamic identities, component permutation checks, ideal limits, pure saturation, and invalid-input checks. These fixtures are confined to tests.

Finalization: `submission.toml` identifies `src/PCSAFT.jl` and the three exported interfaces. Reasoning-based self-review checked coefficient factors, the A.11 reciprocal, derivative signs and reference conditions, composition derivatives, unit conversions, root selection, and rejection of collapsed bubble solutions. No tools, compilation, or tests were run in this frozen attempt; the included self-checks are executable by the runner.