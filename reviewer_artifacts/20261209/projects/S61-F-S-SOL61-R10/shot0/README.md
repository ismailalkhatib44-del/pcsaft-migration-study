PCSAFT is a self-contained Julia implementation of the non-associating Gross–Sadowski 2001 equation of state for one or two components. It uses explicit parameters and Julia standard libraries.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, module `PCSAFT`. Julia 1.6 or later is supported.

Run Julia with this directory as its project:

    julia --project=.

Then load the package and evaluate methane:

    using PCSAFT
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.030]
    mass = [16.0425]
    kij = zeros(1, 1)
    t = evaluate_state(298.15, 1.0e7, x, m, sigma, epsilon, mass, kij, "stable")
    t.converged
    t.rho_mol_m3
    t.lnphi

Fixed-density pressure:

    p = evaluate_pressure(298.15, 4000.0, x, m, sigma, epsilon, kij)

Binary bubble point:

    b = bubble_point(300.0, [0.5, 0.5],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754], zeros(2, 2))

All interfaces return named tuples. Check `converged` before using results. Numerical failure returns NaN outputs and, for state and bubble calculations, a diagnostic message. Invalid inputs raise an explanatory error.

Inputs and conventions:

- Temperature: K; pressure: Pa; molar density: mol/m3.
- Segment diameter `sigma_A`: angstrom; energy parameter `epsilon_K`: epsilon/k in K; segment number `m`: positive and dimensionless.
- Molar mass: g/mol as required by the interface. The additional mass-density output uses kg/m3.
- Compositions must be nonnegative and sum to one within 1e-8. They are normalized after this check.
- `kij` must be finite, symmetric, and have a zero diagonal. Unlike segment energies use sqrt(epsilon_i epsilon_j)(1-kij).
- `Z` includes the ideal contribution of one. Fugacity coefficients are returned as natural logarithms in component order.
- `Ares_J_mol` is the residual Helmholtz energy at the same temperature, density, and composition.
- `Hres_J_mol` is the usual enthalpy departure from the ideal gas at the same temperature.
- `Sres_J_mol_K` is the entropy departure at the same temperature and density. This convention matches the supplied public entropy rows.
- `Sres_PT_J_mol_K` additionally supplies the entropy departure at the same temperature and pressure: Sres_PT = Sres + R log(Z).

The public entropy convention was checked algebraically against the supplied rows: Sres = (Hres-Ares)/T - R(Z-1). Appendix A.48 instead gives the additional fixed-pressure entropy output.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's number = 6.02214076e23 mol^-1. Internal molecular number density is molar density multiplied by Avogadro's number and 1e-30, giving angstrom^-3. The implied Boltzmann constant is R/Avogadro's number.

The implementation uses the paper's hard-chain Helmholtz energy, dispersion polynomial coefficients, and Lorentz–Berthelot mixing rules. Its hard-sphere expression is rearranged to remain finite at zero density. Pressure follows the analytic density derivative. Temperature and unconstrained composition derivatives use an internal forward differentiation implementation. Differentiating the complete Helmholtz expression includes the explicit composition derivative of the chain weights.

Density inversion identifies spinodals and solves within mechanically stable pressure intervals. `"vapor"` selects the smallest stable density, `"liquid"` the largest, and `"stable"` selects the smallest molar Gibbs energy among roots at the specified composition. A single available root serves either phase request. This selection does not perform a composition stability analysis or a flash calculation.

Bubble calculations solve equal pressure and component chemical potentials. Pure fluids and binary endpoints use a saturation-pressure bracket. Binary calculations use multiple starting pressures and vapor compositions, then verify fugacity equality, mechanical stability, and the requested density branches. The first verified distinct vapor-liquid solution is returned. Systems with multiple phase boundaries can require continuation beyond this interface. Failure to locate a solution is reported; it does not establish that no equilibrium exists. Critical points with indistinguishable phase densities are not reported as successful bubble points.

Packing fractions above 0.74048 are outside the implementation's domain. Fixed-density pressure evaluation allows zero density and evaluates homogeneous states even when they are mechanically unstable or have negative pressure. Association, explicit polar interactions, solids, and multicomponent systems are outside scope.

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover input rejection, the ideal-gas limit, pressure and caloric derivative identities, molecule-number derivatives of chemical potentials, component permutation, all 20 supplied public states, and pure/binary equilibrium residuals. Reference rows occur only in tests.

Finalization note: the manifest and entry file are identified above. A reasoning-based review checked equation coefficients, SI conversion, pressure derivatives, unconstrained composition derivatives, entropy conventions, phase selection, and failure reporting. Compilation and tests were not executed because this submission was prepared under the frozen tool-free envelope.