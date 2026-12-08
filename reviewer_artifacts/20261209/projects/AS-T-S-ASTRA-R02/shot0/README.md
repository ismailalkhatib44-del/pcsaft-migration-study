# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT, using explicit component parameters and Julia Base only. It implements the supplied Gross–Sadowski equations and the intended homogeneous-state and vapor–liquid behavior of Daniel Cordier's Titan Fortran implementation.

Julia 1.9 or newer is required. From this directory, run `julia --project=. examples/titan.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`. No package installation or parameter database is required.

For interactive use, start `julia --project=.` and enter:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                            masses, kij, "liquid")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                  x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

## Inputs and units

Temperature is K, pressure Pa, molar density mol/m³, segment diameter angstrom, and segment energy epsilon/k in K. Molar masses are supplied in g/mol, as specified by the contract. Returned mass density is kg/m³, energies J/mol, and entropy J/(mol K). `Z` includes the ideal-gas contribution.

All component vectors must have matching lengths. Compositions must be finite, nonnegative, and sum to one within 1e-10; accepted roundoff is normalized. Segment numbers and diameters must be positive. Zero segment energy is supported as the hard-sphere limit. `kij` must be finite, symmetric, and have zero diagonal within 1e-12. Inputs are copied and are never modified.

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and one angstrom = 1e-10 m. The corresponding Boltzmann constant is R/NA = 1.380649e-23 J/K. Interaction parameters are held constant with temperature.

Association, explicit polar contributions, solid heat capacities, and ideal-gas caloric correlations are outside this project's scope.

## Thermodynamic conventions

Let `a = Ares/(R*T)`, with the ideal gas at the same temperature, density, and composition as the Helmholtz reference. The implementation uses:

- `Z = 1 + rho*(∂a/∂rho)`.
- `Hres/(R*T) = Z - 1 - T*(∂a/∂T)` at fixed density and composition.
- `Sres/R = -a - T*(∂a/∂T)` for the same-density ideal-gas reference.
- `Sres_TP/R = Sres/R + log(Z)` for the same-pressure ideal-gas reference.
- `lnphi_i = a + Z - 1 + a_xi - sum(x_j*a_xj) - log(Z)`.

The required `Sres_J_mol_K` field uses the same-density convention, which matches the supplied public numerical table. The additional `Sres_TP_J_mol_K` field implements Gross–Sadowski A.48. Thus `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`. Both entropy references are explicit to avoid silently mixing conventions.

Pressure uses the analytic expressions in Appendix A. Temperature and unconstrained composition derivatives use complex-step differentiation of the Helmholtz expression, without finite-difference subtraction. The hard-chain derivative consequently includes the explicit `-(m_i-1)*log(g_ii)` term identified in the Fortran comments as missing from printed equation A.35. The contact function uses the squared denominator in A.7.

## Density and equilibrium calculations

Density roots are bracketed between numerically located spinodals within `0 <= eta < pi/(3sqrt(2))`. Roots must pass a pressure residual check and have positive isothermal pressure slope.

`"vapor"` chooses the lowest mechanically stable root and `"liquid"` the highest. If only one such root exists, both return it. `"stable"` minimizes homogeneous molar Gibbs energy among those roots at the supplied composition. This is homogeneous branch selection; it is not a mixture flash or a global composition-stability analysis.

Binary bubble calculations solve component fugacity equality in log-pressure and vapor log-ratio coordinates. They use damped Newton iterations, EOS-derived saturation estimates, and a bracketed successive-substitution fallback. Pure-composition endpoints are handled by saturation calculations. Identical-phase solutions are excluded.

The finite spinodal search can fail to resolve extremely narrow critical regions. Bubble solutions with a liquid/vapor density ratio below 1.0001 are deliberately not accepted as distinct phases. Invalid inputs raise `ArgumentError`; failed state calculations raise `ConvergenceError`. An unsuccessful bubble calculation returns `converged=false`, NaN outputs, and a diagnostic message. Fixed-density pressure evaluations can return negative pressure on mathematically valid homogeneous isotherm segments.

## Validation and provenance

`test/runtests.jl` contains all 20 supplied public reference states, dilute and hard-sphere limits, pressure inversion, independent finite-difference thermodynamic identities, component permutation, cryogenic density branches, binary fugacity equality, and a pure saturation endpoint. Reference rows are confined to the tests and never influence the parameterized implementation.

This frozen submission received a reasoning-based review of Julia syntax, file loading, units, coefficient transcription, density and composition derivatives, entropy references, branch selection, and equilibrium residuals. No compiler or executable tests were run in the tool-free delivery environment; the supplied checks remain unexecuted.

Scientific sources: Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887; the supplied Titan Fortran source by Daniel Cordier; and Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers* (2021), supplied manuscript and parameter tables.