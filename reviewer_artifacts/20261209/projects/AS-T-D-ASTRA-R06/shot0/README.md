# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Only Julia standard libraries are used. Component parameters are supplied explicitly; the numerical implementation contains no compound database, reference-case matching, or property lookup tables.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl` and module is `TitanPCSAFT`.

## Usage

From the project directory:

    julia --project=. examples/titan.jl

Or in Julia:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    state = evaluate_state(
        90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")

    if state.converged
        pressure = evaluate_pressure(
            90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    end

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mass, kij)

Direct loading without package installation is also supported:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

## Inputs and units

All vectors use the same component order.

- Temperature: K; supplied pressure: Pa.
- Density arguments and required density outputs: mol/m³.
- `m`: positive real segment number, not necessarily an integer.
- `sigma_A`: segment diameter in angstrom.
- `epsilon_K`: epsilon/k in K.
- `molar_mass_g_mol`: molar mass in g/mol, as specified by the interface.
- `x`: nonnegative mole fractions summing to one.
- `kij`: finite symmetric matrix with zero diagonal.

Composition sums within 1e-10 of unity are normalized to remove input roundoff. Larger deviations are rejected. Matrix symmetry and diagonal checks allow approximately 1e-12 roundoff. The supplied interaction matrix is held constant during temperature differentiation.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and one angstrom = 1e-10 m. Molecular number density in angstrom^-3 equals molar density multiplied by Avogadro's constant and 1e-30. The implied Boltzmann constant is R divided by Avogadro's constant.

## Returned properties

`evaluate_state` returns:

- `rho_mol_m3`, `rho_mass_kg_m3`, `P_Pa`, and `Z`.
- `Ares_J_mol` and `Hres_J_mol`.
- `Sres_J_mol_K` and `Sres_PT_J_mol_K`, distinguished below.
- `lnphi`, with entries in the input component order.
- `Gres_J_mol`, `mu_res_over_RT`, and packing fraction `eta`.
- `dPdrho_molar`, the pressure derivative with respect to molar density.
- `converged`, requested `phase`, and the number of stable density roots found.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density is supported and returns P = 0, Z = 1, and Ares = 0. An EOS pressure can be negative at prescribed positive density; this interface does not calculate logarithms of pressure or fugacity.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Successful results also include an equilibrium residual. Binary endpoints and one-component inputs use pure saturation.

Invalid inputs raise `ArgumentError`. Unsuccessful state or bubble calculations return `converged=false`, NaN property placeholders, and a diagnostic `message`. Always inspect `converged` before consuming properties.

## Thermodynamic conventions

The reduced residual molar Helmholtz energy is a = Ares/(RT). Its reference is the ideal gas at the same temperature, density, and composition.

Pressure and enthalpy obey:

    Z = 1 + rho * (partial a / partial rho) at fixed T,x
    P = rho * R * T * Z
    Hres/(R*T) = -T * (partial a / partial T) at fixed rho,x + Z - 1

Composition derivatives treat mole fractions independently at fixed molar density. The residual chemical potential includes the projection term from Gross and Sadowski A.33; ln(phi_i) = mu_i_res/(RT) - ln(Z).

The supplied public entropy values are consistent with the residual entropy relative to an ideal gas at the same T and density. Consequently the contract field uses:

    Sres_J_mol_K = -R * (a + T * partial a / partial T)

For the same-T, same-pressure ideal-gas reference used in Gross and Sadowski A.48:

    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)

The returned residual Gibbs energy uses the pressure reference:

    Gres = Ares + R*T*(Z - 1 - log(Z))
         = Hres - T*Sres_PT

The supplied public field labelled compressibility factor contains Z - 1. The validation fixture stores Z after adding one.

## Numerical approach and scope

A shared Helmholtz kernel implements the hard-chain reference and dispersion contributions. First-order forward differentiation is implemented locally for temperature, density, and composition. Pressure has its analytic Appendix A expression; differentiating that expression supplies the isotherm slope.

The implementation uses the squared denominator in A.7 and the reciprocal definition of C1. Differentiating the complete hard-chain energy automatically includes the explicit composition derivative of the chain logarithm omitted in printed A.35.

Density searches use a logarithmic/linear packing-fraction grid, refinement of extrema of the pressure derivative, stationary-point brackets, and safeguarded Newton/bisection iteration. Packing fractions are restricted below pi/(3*sqrt(2)). Mechanically unstable roots are excluded, with a small numerical allowance at marginal roots.

`"vapor"` selects the lowest-density stable root and `"liquid"` the highest. If only one root is found, both requests return that root. `"stable"` selects the minimum homogeneous Gibbs energy among roots at the specified composition. It is a homogeneous-state selection, not a compositional flash calculation.

Binary bubble calculations solve pressure and component chemical-potential equality in logarithmic phase packing fractions and a vapor-composition logit. Damping, regularized steps, and multiple EOS-derived initial estimates are used. Final verification checks extreme phase roots, pressure closure, fugacity equality, and distinct densities. A critical point with coincident phases is not returned as a successful bubble point. Difficult or inaccessible equilibria can return nonconvergence.

Association, polar terms, heat-capacity correlations, solid properties, transport, and the Titan alkanofer model are outside this project's scope.

## Validation

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests include all 20 supplied public states with allowances for displayed rounding and physical-constant precision. Additional checks cover pressure round trips, Helmholtz derivative identities, chemical potentials from extensive-energy differences, entropy reference conversion, component permutation, zero fractions, dilute limits, invalid inputs, Titan liquid/vapor branches, and bubble fugacity equality.

`test/public_states.csv` is a transcription of the supplied frozen public material. These data are used only by the tests.

This artifact was prepared under the tool-free delivery envelope. A reasoning-based equation, unit, interface, and algorithm review was performed. No Julia compilation, test execution, or numerical comparison was performed before freezing; no tests are claimed to have passed.

## Scientific provenance

The mathematical model and universal coefficients follow Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A.

The supplied Daniel Cordier PC-SAFT-Titan Fortran source and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” informed the migration and Titan example. The example uses the supplied Titan nitrogen parameters, which differ from Gross's original nitrogen fit. Fortran database caching, terminal utilities, unfinished association routines, and the erroneous constant-pressure Helmholtz derivative in the legacy enthalpy path are not carried into this implementation.