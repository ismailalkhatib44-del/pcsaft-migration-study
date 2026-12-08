# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the frozen submission contract using explicit parameters and Julia Base only. The test suite uses the `Test` standard library.

The evaluator entry is `src/PCSAFT.jl`, module `PCSAFT`. Function names are declared in `submission.toml`.

## Usage

Start Julia with this project active:

    julia --project=.

Then:

    using PCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(
        90.0, 150000.0, x, m, sigma, epsilon, masses, kij, "liquid")
    @show liquid.converged liquid.rho_mol_m3 liquid.lnphi

    if liquid.converged
        check = evaluate_pressure(
            90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, kij)
        @show check.P_Pa check.Z
    end

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, masses, kij)
    @show bubble.converged bubble.P_Pa bubble.y_vapor

For a pure component, use length-one vectors and a 1-by-1 zero interaction matrix:

    methane = evaluate_state(
        298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.030],
        [16.0425], zeros(1, 1), "stable")

All outputs are named tuples. Always inspect `converged` before using a numerical result.

## Inputs and units

The argument order is defined by the signatures above and the docstrings.

- Temperature: K.
- Pressure: Pa.
- Density: mol/m3.
- Segment diameter `sigma_A`: angstrom.
- Segment energy `epsilon_K`: epsilon/k in K.
- Segment count `m`: positive, dimensionless, and not necessarily integral.
- Molar-mass input: g/mol, as required by the interface.
- Composition: nonnegative mole fractions summing to one.
- `kij`: finite symmetric matrix with zero diagonal.

Input vectors are copied. A composition sum within 1e-10 of one is normalized to remove rounding error. Larger errors are rejected. Dimensions, finite values, positive temperature/pressure, and positive component parameters are checked.

Molar masses affect the additional `rho_mass_kg_m3` output, not the molar EOS.

The constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol^-1, and k_B = R/N_A. Internally, molecular number density is expressed in molecules/angstrom^3.

## Thermodynamic conventions

Let a = Ares/(RT), evaluated at temperature T, molar density rho, and composition x.

The returned properties are:

    Z = 1 + rho * (partial a / partial rho)_(T,x)
    Ares = R*T*a
    Hres = R*T*(-T*(partial a / partial T)_(rho,x) + Z - 1)
    Sres = R*(-a - T*(partial a / partial T)_(rho,x))

`Z` is the total compressibility factor. The supplied EgiChem table displays `Z-1` in its original compressibility field.

`Sres_J_mol_K` is the entropy departure from an ideal gas at equal temperature and density. This convention agrees with the supplied public reference values. The additional `Sres_PT_J_mol_K` uses the ideal gas at equal temperature and pressure:

    Sres_PT = Sres + R*log(Z)

The latter is the convention of Gross and Sadowski equation A.48. These two entropy departures must not be interchanged.

The chemical potential uses independent composition derivatives at fixed total number density:

    mu_res/(RT) = a + Z - 1 + a_xi - sum(x_j*a_xj)
    lnphi_i = mu_res/(RT) - log(Z)

The internal derivative calculations do not normalize independently perturbed mole fractions. `lnphi` is a fugacity coefficient logarithm, not an activity coefficient.

## Numerical behavior

The common Helmholtz kernel implements the hard-chain and dispersion contributions. Pressure uses analytic PC-SAFT expressions. An internal scalar forward derivative propagates temperature, density, and composition derivatives without external packages.

The hard-sphere energy is rearranged into density-independent moment ratios, avoiding a 0/0 expression at zero density. Logarithms use `log1p` where appropriate.

Pressure inversion resolves monotonic intervals separated by spinodals. It combines logarithmic and linear density sampling, local refinement of slope extrema, and safeguarded pressure iteration. The packing fraction is restricted below pi/(3*sqrt(2)).

- `"vapor"` selects the lowest-density mechanically admissible root.
- `"liquid"` selects the highest-density mechanically admissible root.
- `"stable"` selects the lowest molar Gibbs energy among those homogeneous roots at the specified composition.

When there is only one admissible root, all three selections return it. The stable selector does not perform a composition stability analysis or a multiphase flash.

Bubble calculations solve both component fugacity equalities with log pressure and a vapor-composition log ratio. EOS-derived pure saturation and liquid fugacity estimates supply starting points; additional deterministic starts are available. The solver uses damped Newton iteration and a fugacity-substitution fallback. An accepted result must have distinct liquid and vapor densities. Exact pure endpoints reduce to a pure saturation calculation.

A numerically unresolved state, absent coexistence, or insufficiently separated critical phases returns `converged=false`; such results contain NaNs. Invalid input raises an explanatory error. Extreme parameter combinations can also produce a clear numerical error. Root discovery and bubble convergence are numerical procedures, not guarantees for every possible parameter set.

The fixed-density pressure function supports rho=0 and directly evaluates the EOS, including negative pressures at unstable densities. Its `converged` flag reports successful evaluation, not phase stability.

Association, polar terms, ideal-gas heat capacities, transport, and the full Titan alkanofer model are outside this project's scope.

## Scientific basis and migration decisions

The equations and universal coefficients come from the supplied Gross and Sadowski (2001), Industrial & Engineering Chemistry Research 40, 1244-1260, especially Table 1 and Appendix A.

The supplied Daniel Cordier Titan Fortran implementation provides the migration baseline and N2/CH4 example parameters. The supplied Cordier et al. (2021) paper provides the application context.

The implementation retains the square in the second denominator of the contact correlation, the reciprocal definition of C1, and the full derivative of the chain energy. Differentiating the chain energy automatically includes the explicit -(m_k-1)*log(g_kk) contribution missing from printed equation A.35.

The legacy optional enthalpy procedure is replaced by a fixed-density derivative of reduced Helmholtz energy. The public contract's gas constant replaces the older Fortran constants. Database paths, console formatting utilities, global initialization state, and incomplete association code are not required.

## Tests and review status

Run:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests include all 20 supplied public reference states with tolerances accounting for displayed precision, pressure/density round trips, ideal-gas limits, independent finite-difference thermodynamic checks, component permutation, input validation, the Titan binary density example, and bubble fugacity equality.

Public rows and named component fixtures exist only in the tests. Runtime calculations neither read them nor identify benchmark cases.

This project was finalized in a tool-free conversation. No Julia loading, compilation, execution, or numerical test was performed before freezing. The completed self-review was reasoning-based: equation and coefficient transcription, unit conversions, derivative constraints, entropy conventions, API fields, branch selection, endpoint handling, and failure reporting. The manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`.