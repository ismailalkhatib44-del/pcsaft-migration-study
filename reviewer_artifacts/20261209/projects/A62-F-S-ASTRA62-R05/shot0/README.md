# ChainEOS

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit molecular parameters and requires no external packages.

The evaluator manifest is `submission.toml`. The entry file is `src/ChainEOS.jl`, which defines the module `ChainEOS`.

## Usage

Start Julia in the project directory with `julia --project=.` and enter the following expressions.

    using ChainEOS

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    st = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    st.rho_mol_m3
    st.Z
    st.lnphi

    fixed = evaluate_pressure(298.15, st.rho_mol_m3, x, m, sigma, epsilon, kij)

    bp = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    bp.converged && println((bp.P_Pa, bp.y_vapor))

For a pure fluid, use one-element parameter and composition vectors and `zeros(1,1)` for the interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                             [150.030], [16.0425], zeros(1,1), "stable")

## Units and conventions

- Temperature is in K, pressure in Pa, and molar density in mol/m³.
- Segment number `m` is dimensionless, `sigma_A` is in angstrom, `epsilon_K` is the segment energy divided by Boltzmann's constant in K, and input molar masses are in g/mol.
- Composition vectors contain mole fractions in component order. Their sum must equal one within 1e-8. The interaction matrix must be symmetric with a zero diagonal.
- Energies are in J/mol, entropies in J/(mol K), and mass density in kg/m³.
- `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of the fugacity coefficients.
- `Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference, consistent with the supplied public results. The additional `Sres_TP_J_mol_K` uses the same-temperature, same-pressure reference of Appendix A.48 and equals `Sres_J_mol_K + R*log(Z)`.
- The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. The internal number density in inverse cubic angstrom is molar density times Avogadro's constant times 1e-30.

## Model and numerical methods

The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A.

The Helmholtz energy combines hard-chain and dispersion contributions with Lorentz–Berthelot combining rules and the supplied binary interaction parameter. The pressure uses an analytical density derivative. Complex-step differentiation of the complete Helmholtz expression provides temperature and composition derivatives. In particular, the composition derivative includes the explicit mole-fraction weights of the chain bonding term.

The density solver searches for mechanically stable intervals below the closest-packing bound and inverts the pressure on each interval. `"vapor"` selects the lowest-density root and `"liquid"` the highest-density root. Both return the available root on a single-root isotherm. `"stable"` minimizes Gibbs energy among homogeneous roots at the specified composition. This selection does not perform a multiphase flash.

The bubble solver uses damped Newton iterations in logarithmic densities and vapor mole ratio. It checks the density branches, local stability, and component fugacity equality before returning a successful result. Pure endpoints are supported. Very near a critical point, at extreme parameter ratios, or where no distinct vapor-liquid equilibrium exists, the search may return `converged=false` with NaN outputs. The solver does not establish global stability against additional liquid phases.

Invalid inputs raise descriptive exceptions. The fixed-density function retains algebraic pressures in unstable regions and supports the zero-density ideal-gas limit. Check `converged` on returned calculations.

## Self-checks

Run `julia --project=. test/runtests.jl` from the project directory.

The test suite includes all 20 supplied public homogeneous states, pressure inversion, a Helmholtz density derivative check, component permutation, residual-property identities, bubble fugacity closure, pure endpoints, and invalid inputs.

The submission received a reasoning-based review of the coefficient transcription, moment reduction, SI conversions, derivative identities, density-root selection, entropy reference, and equilibrium equations. Compilation and numerical tests were unavailable before the artifact was frozen. The included tests have therefore not been executed.