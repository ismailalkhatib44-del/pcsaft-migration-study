# PCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state for one or two components. It accepts explicit component parameters and a symmetric interaction matrix. It uses no external packages, thermodynamic implementations, executables, or runtime reference tables.

The evaluator entry points are defined in `submission.toml`; the entry file is `src/PCSAFT.jl` and the module is `PCSAFT`.

## Usage

From the project directory, start Julia with `julia --project=.` and load the package:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(
        423.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

    if state.converged
        pressure = evaluate_pressure(
            423.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
        )
        fugacity_coefficients = exp.(state.lnphi)
    end

    bubble = bubble_point(
        220.0, [0.3, 0.7], m, sigma, epsilon, mass, kij
    )

Direct inclusion also works:

    include("src/PCSAFT.jl")
    using .PCSAFT

Always inspect `converged` before using calculated results.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns a named tuple containing:

- `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`
- `lnphi` in component order and `converged`
- Additional fields: `rho_mass_kg_m3`, `Sres_TP_J_mol_K`, `Gres_J_mol`, `P_Pa`, `eta`, and `message`

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, `eta`, and `message`.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` requires two component entries. It returns `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`, with diagnostic fields. An exactly zero liquid fraction is treated as a pure-fluid saturation endpoint.

Temperature is in K, pressure in Pa, molar density in mol/m3, energies in J/mol, and entropy in J/(mol K). Segment count `m` is dimensionless, `sigma_A` is in angstrom, `epsilon_K` means epsilon/k in K, and the explicitly named molar-mass input is in g/mol. Mass density is returned in kg/m3. Mass does not affect the EOS itself.

Constants are:

- R = 8.31446261815324 J/(mol K), as required by the contract
- Avogadro constant = 6.02214076e23 mol^-1
- One cubic angstrom = 1e-30 m3
- Pi is Julia's Float64 representation of pi

The implementation does not restrict segment count to integers or to values at least one. Positive finite component parameters are accepted. Composition must be nonnegative and sum to one within 1e-8; small normalization drift is corrected at the public interface. The interaction matrix must have a zero diagonal and be symmetric within numerical roundoff. Accepted off-diagonal roundoff is symmetrized.

## Residual-property conventions

Let a = Ares/(nRT). The implementation computes:

    Z = 1 + rho * da/drho
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres_Trho = R*(-T*da/dT - a)
    Sres_TP = Sres_Trho + R*log(Z)
    Gres_TP = R*T*(a + Z - 1 - log(Z))

The temperature derivative holds molecular density and composition fixed.

`Sres_J_mol_K` is `Sres_Trho`: it uses the ideal gas at the same temperature and density. This matches the supplied public reference entropy rows to their displayed precision. The paper's Eq. A.48 instead uses the ideal gas at the same temperature and pressure. That convention is returned separately as `Sres_TP_J_mol_K`.

Consequently, `Hres - T*Sres_TP`, rather than `Hres - T*Sres_Trho`, equals the returned Gibbs residual.

`Z` is the total compressibility factor. The supplied EgiChem display labeled “Compressibility factor” is Z minus one; the validation fixture stores the supplied corrected total Z.

Fugacity coefficients are returned logarithmically. Composition derivatives are taken independently at fixed molecular density without renormalizing the differentiated composition.

## Scientific implementation

The model follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, particularly Appendix A, together with the supplied Gross Fortran source.

The residual Helmholtz energy contains the hard-sphere reference, chain formation, and first- and second-order dispersion contributions. The implementation retains the Fortran coefficient precision. Unlike interactions use the arithmetic mean of segment diameters and the geometric energy mean multiplied by 1 minus kij.

A small internal directional differentiation type evaluates first and second derivatives of the common Helmholtz kernel. This keeps pressure, fugacity, and caloric properties consistent. It also avoids directly copying these identified defects:

- The missing inverse on the expanded right side of paper Eq. A.11.
- The missing division by zeta3 in the third hard-sphere term of the supplied Fortran `P_EOS`.
- The missing direct derivative of the chain composition prefactor in paper Eq. A.35.

The hard-sphere energy is rearranged algebraically to remove divisions by density. Polynomial evaluation and `log1p` avoid zero-density inverse powers and unnecessary dilute-limit cancellation.

Association, explicit polar terms, parameter regression, heat capacities, and a general flash calculation are outside this project's interfaces.

## Root and coexistence behavior

Density calculations partition the isotherm at stationary points and refine pressure roots with safeguarded Newton iteration. Extrema of the pressure derivative receive additional refinement to help detect narrow near-critical loops.

Only roots with positive pressure derivative are admitted:

- `"vapor"` selects the lowest-density admissible root.
- `"liquid"` selects the highest-density admissible root.
- `"stable"` selects the lowest Gibbs energy among the homogeneous roots.

When only one admissible root exists, all three choices select it. `"stable"` does not perform a global mixture phase-stability or phase-split calculation.

Packing fractions are restricted below pi/(3*sqrt(2)). Zero molar density is supported by the fixed-density pressure interface. A fixed-density state can have a negative calculated pressure; this does not by itself make evaluation of the EOS unsuccessful.

The bubble solver uses equality of both component fugacities, logarithmic pressure, a vapor composition log-ratio, multiple initial states, and damped Newton iteration. Density roots are recomputed on the requested liquid and vapor branches. Pure saturation estimates are optional initializers; a component need not itself be subcritical for the binary calculation.

A successful bubble result must have distinct phase packing fractions and satisfy fugacity closure. Packing fraction is used for this distinction because a polymer-rich liquid need not have a larger molar density than a solvent-rich vapor. The solver reports failure if it cannot establish coexistence. Very near criticality, extreme parameters, or difficult additional phase behavior may prevent convergence; failure is not evidence that no physical solution exists.

Invalid inputs raise descriptive errors. Unsuccessful density or coexistence searches return `converged=false` and a message, with NaN result fields where no accepted result exists.

## Self-checks and provenance

Run:

    julia --project=. test/runtests.jl

Alternatively, use the standard Julia package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests include all 20 supplied public reference states, pressure–density round trips, temperature and density finite-difference checks independent of the internal differentiation type, Gibbs/fugacity identities, permutation invariance, zero-fraction and dilute limits, invalid input checks, and binary/pure-endpoint coexistence closure.

The fixture values come exclusively from the supplied frozen public table. N2 uses the frozen study parameters, not the different nitrogen parameters in the paper's Table 2. Fixture identifiers and compound names are used only in tests; the EOS never reads these fixtures or identifies a state by its inputs.

The reference comparisons allow for displayed rounding and differences between historical and contract constants. Bubble checks establish thermodynamic closure; the packet supplies no independent numerical bubble-point reference.

Finalization note: the manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`. Static reasoning checks covered formulas, units, derivative constraints, API fields, and failure handling. No tools, compilation, or numerical execution were available before freezing this project. The included tests have not been run, and their results are not claimed.