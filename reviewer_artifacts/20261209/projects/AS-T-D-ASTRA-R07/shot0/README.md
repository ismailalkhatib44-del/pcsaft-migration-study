# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit molecular parameters. It requires Julia 1.9 or later and has no external dependencies.

The interoperability manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT` and the functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

## Usage

From this project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

A binary state calculation:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma_A, epsilon_K,
                       mass_g_mol, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma_A,
                          epsilon_K, kij)
    b = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)

For a pure fluid, supply vectors of length one and a 1 by 1 zero interaction matrix to the state and pressure functions. The binary bubble function accepts pure-composition endpoints such as `[0.0, 1.0]`.

Inputs are temperature in K, pressure in Pa, molar density in mol/m3, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Segment counts and interaction parameters are dimensionless.

All component vectors use the same order. Mole fractions must be nonnegative and sum to one; deviations no larger than 1e-8 are normalized as rounding corrections. The interaction matrix must be finite, symmetric, and have zero diagonal. Input arrays are not modified.

## Results and conventions

`evaluate_state` returns a named tuple containing:

- `rho_mol_m3`, `rho_mass_kg_m3`, `Z`, and `eta`.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `lnphi`, `mu_res_over_RT`, and `converged`.
- `P_Pa`, `Sres_PT_J_mol_K`, and `Gres_J_mol`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`. At zero density, it returns P=0, Z=1, and Ares=0. A prescribed-density calculation evaluates the homogeneous EOS and can return negative pressure or an unstable state.

`bubble_point` returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

The reduced residual Helmholtz energy is a=Ares/(RT). Temperature derivatives hold molecular density and composition fixed. The property definitions are:

    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres = R*(-a - T*da/dT)
    Sres_PT = Sres + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

The required `Sres_J_mol_K` field uses the same-temperature, same-density ideal-gas reference supported by the supplied public table. The pressure-reference entropy from Gross–Sadowski Appendix A.48 is returned separately as `Sres_PT_J_mol_K`. Enthalpy's ideal-gas reference depends only on temperature.

The public reference field labelled “Compressibility factor” contains Z-1. This library returns the full Z.

The gas constant is exactly the contract value R=8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol^-1; one angstrom is 1e-10 m. Internal molecular density equals external molar density times Avogadro's constant times 1e-30. Pressure uses R directly, equivalently kB=R/Avogadro.

Explicit `kij` values are held constant during temperature differentiation. Molar masses affect conversion to mass density, not the molar EOS.

## Numerical behavior

The shared Helmholtz formulation contains hard-chain and dispersion terms, with the universal constants from Gross and Sadowski (2001), Table 1. Composition and temperature derivatives use an internal first-order dual-number implementation. Composition derivatives are unconstrained internally, consistent with Appendix A.33.

The density solver searches packing fractions below pi/(3*sqrt(2)), locates pressure extrema, and refines roots on mechanically stable intervals. `"vapor"` selects the lowest-density root and `"liquid"` the highest-density root. If there is only one root, both requests return it. `"stable"` selects the root with minimum molar Gibbs energy at the supplied composition. This is homogeneous root selection, not a multicomponent phase-stability or flash calculation.

The bubble solver uses equality of component fugacities, log pressure, and vapor-composition log odds. Starting estimates come from EOS pure-fluid saturation calculations, followed by deterministic alternative starts if necessary. Damped iteration and final residual checks prevent unconverged results from being returned as successes. Distinct phase packing fractions are required; numerically indistinguishable phases near criticality can produce a convergence error.

Successful calls return `converged=true`. Invalid inputs raise argument or domain errors. Unsuccessful numerical calculations raise `ConvergenceError` with a diagnostic message. All iterative searches are bounded.

Association, polar contributions, transport calculations, and empirical heat-capacity routines are outside this project's scope.

## Scientific basis and review

The implementation follows the supplied Gross and Sadowski paper, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI: 10.1021/ie0003887, particularly Appendix A.

The supplied PC-SAFT-Titan Fortran implementation by Daniel Cordier and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” provided migration context and the nitrogen–methane example parameters.

The implementation retains the squared contact-function denominator, reciprocal C1 definition, negative C2 sign, and the hard-chain composition term omitted from printed equation A.35. Differentiating the complete Helmholtz expression includes that term automatically. Enthalpy uses the fixed-density derivative of reduced Helmholtz energy, correcting the legacy optional enthalpy path.

The tests include the 20 supplied public reference rows, pressure round trips, finite-difference thermodynamic identities, mole-number derivatives of total residual Helmholtz energy, component permutation, dilute limits, invalid inputs, and bubble-point closure. Public data are used only by tests; production calculations contain no case lookup or compound-name dispatch.

Finalization status: coefficient transcription, units, derivative constraints, interfaces, and thermodynamic identities received a reasoning-based review. No compilation, execution, or numerical tests were performed in the tool-free delivery environment. The manifest and entry file above identify the complete project for runner validation.