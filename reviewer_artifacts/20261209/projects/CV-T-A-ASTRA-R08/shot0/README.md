# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries. The scientific basis is Gross and Sadowski (2001), Table 1 and Appendix A, with the supplied Daniel Cordier Titan implementation as the migration source.

Requires Julia 1.9 or later. From the project directory:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

No thermodynamic database, external executable, downloaded package, or reference lookup is used by the implementation.

## Usage

    using TitanPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    state = evaluate_state(110.0, 500000.0, x, m, sigma, epsilon, mw, kij, "liquid")
    pressure = evaluate_pressure(110.0, 26000.0, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)

Check `converged` before using a result. Invalid inputs raise an informative exception. Failed state or bubble searches return `converged=false`, NaN result fields, and a diagnostic message.

All component vectors share the same order. Compositions must be nonnegative and sum to one within 1e-10; only discrepancies within that tolerance are normalized. Parameters must be finite and positive. The interaction matrix must be symmetric with zero diagonal. Inputs are copied, and calls share no mutable calculation state.

## Units and thermodynamic conventions

Temperature is K, pressure Pa, density mol/m3, energy J/mol, and entropy J/(mol K). The explicitly named inputs `sigma_A` and `molar_mass_g_mol` use angstrom and g/mol respectively, as required by the interface. `epsilon_K` means epsilon/kB.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one cubic angstrom = 1e-30 m3. Pressure uses R directly. Molar masses affect only conversion to mass density.

`Z` is the total compressibility factor, including the ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` uses Appendix A.46.

The supplied public entropy numbers use the same-temperature, same-density ideal-gas reference. Consequently:

- `Sres_J_mol_K` = -R(a + T da/dT), matching those public values.
- `Sres_PT_J_mol_K` adds R log(Z), giving the same-temperature, same-pressure residual entropy in Appendix A.48.
- Here a = Ares/(RT), and the temperature derivative holds molar density and composition fixed.

These definitions satisfy Hres = Ares + T Sres(T,rho) + RT(Z-1). Fugacity coefficients satisfy ln(phi_i) = mu_i_res/(RT) - ln(Z); both `lnphi` and `phi` are returned.

Interactions are constant supplied kij values. Association, explicit polar terms, and the legacy empirical ideal-gas heat-capacity fits are outside this implementation's scope.

## Numerical implementation

One Helmholtz kernel supplies hard-chain and dispersion contributions. Pressure uses the analytic density derivative from Appendix A. Composition and temperature derivatives use complex-step differentiation of the same kernel. Composition derivatives hold total molar density fixed and vary independent mole fractions without internal normalization.

This preserves the source's correction to the omitted chain-composition term in printed equation A.35 automatically. The squared denominator in A.7, inverse in C1, and negative sign in C2 are retained. Caloric quantities use fixed-density derivatives of reduced Helmholtz energy, correcting the legacy constant-pressure enthalpy differentiation.

Density calculations locate spinodals and bracket pressure roots on monotone intervals below the close-packing limit. `"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. `"stable"` selects the lowest homogeneous molar Gibbs energy. When only one root exists, all selectors return it. This is homogeneous root selection, not a general mixture flash or global phase-stability analysis.

Bubble calculations solve pressure equality and both component chemical-potential equalities in logarithmic density and logit composition coordinates. Damping, multiple parameter-derived starts, mechanical-stability checks, and independent phase-root verification prevent a coincident homogeneous solution from being reported as coexistence. Binary endpoints use pure-component saturation. Critical states with indistinguishable phase densities and searches that do not converge are reported as failures. Extremely narrow phase loops or unusual parameter sets can exceed the bounded numerical search.

Fixed-density pressure evaluation accepts zero density as the exact ideal-gas limit. It also returns negative calculated pressures and mechanical-stability information, allowing examination of homogeneous metastable or unstable states.

## Provenance and verification

Scientific references supplied with the task:

- Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.
- Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” supplied manuscript and accompanying Titan Fortran implementation.
- Supplied frozen public density, caloric, fugacity, and bubble references.

`test/runtests.jl` includes all 20 public homogeneous states, six fugacity cases, nine bubble cases, pressure round trips, thermodynamic identities, component permutation, the dilute limit, a numerical Helmholtz derivative check, and invalid-input checks. Reference values occur only in tests.

Final submission entry: `submission.toml` identifies `src/TitanPCSAFT.jl` and module `TitanPCSAFT`. Reasoning-based self-review checked equations, coefficient transcription, unit conversions, entropy conventions, independent composition derivatives, phase selection, and failure handling. No compilation or tests were executed in the frozen tool-free attempt; the included tests remain to be run.