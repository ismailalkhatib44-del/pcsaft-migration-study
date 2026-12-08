# GrossPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied `PC_SAFT_PROP.f` property routines.

The submission manifest is `submission.toml`. The entry file is `src/GrossPCSAFT.jl`. Julia 1.6 or later is required. There are no external package dependencies.

## Usage

Start Julia from the project directory with `julia --project=.` and enter

    using GrossPCSAFT

    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)

    state = evaluate_state(548.15, 8e6, x, m, sigma, epsilon,
                           mass, kij, "stable")
    pressure = evaluate_pressure(548.15, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                             [150.03], [16.0425], zeros(1,1), "stable")

All functions return named tuples. Check `converged` before using a bubble result.

## Units and conventions

- Temperature is in K, pressure in Pa, molar density in mol/m³ and mass density in kg/m³.
- Component parameters are segment number, segment diameter in Å, energy divided by Boltzmann's constant in K, and molar mass in g/mol.
- Mole fractions must be nonnegative and sum to one within 1e-8. The interaction matrix must be symmetric with zero diagonal.
- `Z` includes the ideal contribution. `lnphi` contains natural logarithms of fugacity coefficients in component order.
- `Ares_J_mol` is the residual Helmholtz energy at the imposed temperature and density. `Hres_J_mol` is the residual enthalpy.
- `Sres_J_mol_K` uses the ideal reference at equal temperature and density, consistent with the supplied public numerical table. The additional `Sres_PT_J_mol_K` applies the Appendix A.47 correction of R log(Z) for an ideal reference at equal temperature and pressure. `Gres_J_mol` uses the latter convention.
- The gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹. One cubic angstrom equals 10⁻³⁰ m³.

## Numerical method

The implementation evaluates a single reduced Helmholtz-energy expression with second-order forward differentiation. This supplies pressure, isothermal stiffness, caloric derivatives and composition derivatives without finite-difference step selection. The dispersion constants retain the precision of the supplied Fortran source. The compressibility correction uses the reciprocal specified in Gross's source comment concerning equation A.11.

The density solver brackets increasing-pressure intervals using extrema of the isotherm and applies safeguarded Newton iteration. The `"vapor"` and `"liquid"` options select the lowest and highest available mechanically stable density roots. `"stable"` selects the lowest residual Gibbs energy among those roots at fixed composition. This homogeneous selection does not perform a multicomponent flash.

The binary bubble solver uses logarithmic fugacity equalities, pressure and vapor composition updates, and separately resolved liquid and vapor branches. Pure-composition endpoints use a scalar saturation calculation. Failed coexistence searches return `converged=false` and NaN values. Very near criticality, unresolved phase separation can prevent convergence. The solver does not perform a global liquid-liquid or multiphase stability search.

Invalid inputs raise exceptions. Fixed-density evaluations retain the EOS pressure even on tensile or mechanically unstable portions of an isotherm. Packing fractions above π/(3√2) are rejected.

## Verification

Run the included checks with `julia --project=. test/runtests.jl`.

The tests cover selected supplied public results, thermodynamic derivative identities, pressure inversion, fugacity consistency, binary coexistence, pure endpoints and input rejection. The public values occur only in the tests.

The one-shot submission was reviewed by reasoning through the coefficient transcription, density conversion, Helmholtz derivatives, entropy reference, root selection, and coexistence equations. Compilation and numerical tests were unavailable before submission, so the included tests have not been executed.