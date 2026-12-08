# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Only Julia standard libraries are used. Parameters are explicit; no database, compound-name dispatch, external executable, or reference-table lookup participates in calculations.

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

Run `julia --project=. examples/titan.jl`, or start Julia with `julia --project=.` and enter:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma,
                          epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using a result. Invalid inputs raise descriptive exceptions. Failed root searches or bubble calculations return `converged=false`; numerical singularities can raise a clear error.

Inputs use K, Pa, mol/m³, angstrom for `sigma_A`, kelvin for `epsilon_K`, and g/mol for the contract's `molar_mass_g_mol`. Outputs use SI, including kg/m³ for the optional mass density. Compositions must be nonnegative and sum to one within 1e-8; accepted rounding discrepancies are normalized. Interaction matrices must be symmetric with zero diagonal. Their entries are held constant with temperature.

## Thermodynamic conventions

The kernel implements the hard-chain and dispersion contributions in the supplied Cordier implementation, including its corrected contact-value denominator and full chain composition derivative. The universal coefficients are the supplied Gross–Sadowski coefficients.

With `a = Ares/(R*T)` and molar density `r`:

- `Z = 1 + r*(∂a/∂r)_T,x`, including the ideal contribution.
- `Ares = R*T*a`.
- `Hres = R*T*(-T*(∂a/∂T)_r,x + Z - 1)`.
- `Sres = -R*(a + T*(∂a/∂T)_r,x)`.
- `mu_res_RT[i] = a + Z - 1 + ∂a/∂x[i] - Σ x[j]*∂a/∂x[j]`.
- `lnphi[i] = mu_res_RT[i] - log(Z)`.

`Ares` and the required `Sres_J_mol_K` refer to an ideal gas at the same temperature and density. This entropy convention matches the supplied public values. The additional `Sres_TP_J_mol_K` uses the same-temperature, same-pressure reference and equals `Sres + R*log(Z)`. Fugacity coefficients use the pressure reference. These distinctions matter when checking thermodynamic identities.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and one angstrom = 1e-10 m. Thus the consistent Boltzmann constant is `R/N_A`. The public reference's displayed “compressibility factor” is Z−1; this implementation returns Z.

## Numerical behavior

A small, internal second-order forward derivative type differentiates the Helmholtz expression. Pressure, chemical potentials, temperature derivatives, and mechanical stability therefore share one thermodynamic kernel. The hard-sphere expression is rearranged to remain regular at zero density.

Pressure inversion locates spinodals on a mixed density mesh and solves bracketed monotone intervals with safeguarded Newton steps. Vapor selects the lowest mechanically stable root; liquid selects the highest. When only one root exists, both select that root. Stable selects the lowest Gibbs energy among homogeneous roots at the given composition; it is not a mixture stability test or a flash.

Bubble calculations solve pressure equality and component chemical-potential equality using logarithmic densities and a vapor-composition logit. Damping, multiple starts, residual checks, positive compressibility, and independent branch checks are applied. Pure composition endpoints are supported. A numerically indistinct critical state is rejected rather than reported as a two-phase bubble point.

Pressure inversion searches packing fractions below 0.999999. Bubble iterates stay below 0.95 and require a liquid/vapor density ratio above 1.001 at convergence. Extremely close critical points, exotic parameter sets, or unresolved narrow spinodal intervals may fail. Fixed-density evaluation supports every finite nonnegative density with packing fraction below one, including negative-pressure or mechanically unstable homogeneous states.

Association, polar contributions, ideal-gas heat-capacity correlations, solids, and multiphase flash calculations are outside this project's scope. The unfinished association routine and empirical sound-speed heat-capacity adjustments in the Fortran source are not used.

## Validation and migration review

Run:

    julia --project=. -e 'using Pkg; Pkg.test()'

The included tests cover all 20 rounded public states, pressure closure, Helmholtz derivative identities, chemical potentials, dilute limits, phase branches, bubble fugacity equality, component permutation, and invalid inputs.

The submission was reviewed by reasoning only, as required by the tool-free delivery envelope. No compilation or tests were executed during preparation. The review checked units, coefficient transcription, derivative chain rules, entropy references, mole-weighted mass conversion, zero-density behavior, endpoint compositions, and nonlinear-solver failure reporting.

The migration replaces the duplicated Fortran density kernels with one Helmholtz kernel, avoids saved mutable calculation state, and corrects residual enthalpy evaluation to use a temperature derivative of dimensionless Helmholtz energy at fixed density. It also replaces unguarded pressure Newton iterations and process termination with bracketed searches and explicit outcomes.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan Fortran 2008 implementation and documentation; Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The supplied Titan documentation requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or Cordier et al. (2021). Public numerical fixtures are the supplied frozen EgiChem table. No FOUL library code is included.