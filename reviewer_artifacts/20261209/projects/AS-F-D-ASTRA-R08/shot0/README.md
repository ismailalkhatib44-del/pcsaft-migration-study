# Self-contained non-associating PC-SAFT

This Julia project implements the hard-chain and dispersion PC-SAFT model of Gross and Sadowski, Industrial &amp; Engineering Chemistry Research 40 (2001), 1244–1260, using the supplied paper, equation images, and submission contract.

The discovery manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`. Only Julia standard libraries are used. Julia 1.6 or later is supported.

## Inputs and units

All component vectors share the same order. Supply one or two components, with:

- Temperature in K and pressure in Pa.
- Molar density in mol/m³.
- Segment number `m`, strictly positive; values below one are allowed.
- Segment diameter `sigma_A` in ångström.
- Segment energy `epsilon_K = epsilon/k` in K.
- Molar mass in g/mol, as specified by the interface.
- A finite symmetric `kij` matrix with zero diagonal.
- Nonnegative mole fractions summing to one. Deviations within 1e-8 are normalized to remove roundoff.

The implementation uses R = 8.31446261815324 J/(mol K) and N_A = 6.02214076e23 mol⁻¹. Molecular density in Å⁻³ is molar density multiplied by N_A × 1e-30. Mass density is returned in kg/m³.

Association and explicit polar contributions are outside scope. No compound database, external executable, downloaded data, or external thermodynamic implementation is used by the source module.

## Usage

Start Julia with this directory as its project:

    julia --project=.

Then, for example:

    using PCSAFT

    x = [0.4, 0.6]
    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    state = evaluate_state(
        330.0, 4.0e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        330.0, 1500.0, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        250.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before using numerical outputs.

### Homogeneous states

The positional signature is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Required outputs are `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`.

Additional outputs are `rho_mass_kg_m3`, `Sres_TP_J_mol_K`, `Gres_J_mol`, and a diagnostic `message`.

`"vapor"` selects the lowest-density mechanically admissible root; `"liquid"` selects the highest-density admissible root. If only one admissible root exists, both select that root. `"stable"` selects the minimum molar Gibbs energy among homogeneous roots at the supplied composition. It is not a global mixture stability analysis or a flash calculation.

### Fixed-density pressure

The positional signature is:

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Outputs are `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`. Density zero returns the analytic ideal-gas limit. Negative pressure at an otherwise valid fixed density is returned as an EOS result; this does not imply a stable positive-pressure state.

### Bubble points

The positional signature is:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Outputs are `P_Pa`, `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.

Binary composition endpoints reduce to pure-fluid saturation, with the absent component remaining absent. One-component input is also accepted for saturation calculations.

The solver checks pressure equality, component fugacity equality, positive mechanical slopes, density ordering, and agreement with the outer density branches. Collapsed single-phase solutions are rejected. Nearly coalesced phases, with a logarithmic liquid/vapor density ratio at or below 1e-4, are reported as unsuccessful.

## Thermodynamic conventions

Let a = Ares/(RT), expressed per mole, and let a_T denote its derivative at fixed molar density and composition. The implementation returns:

    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres = R*(-T*a_T - a)
    Sres_TP = Sres + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

`Sres_J_mol_K` uses the ideal-gas reference at matching temperature and density. This is the convention represented by the supplied public table. `Sres_TP_J_mol_K` uses the ideal-gas reference at matching temperature and pressure, as in paper equation A.48.

The public table's displayed “compressibility factor” is Z−1. This implementation returns the full Z.

Composition differentiation treats the mole fractions as independent variables internally and applies the chemical-potential projection in A.33. It does not renormalize fractions during differentiation. Thus the full derivative of A.4 includes the explicit chain-weight derivative missing from printed A.35.

## Scientific and numerical implementation

The universal constants are transcribed from Table 1. Temperature-dependent diameters, hard-chain energy, dispersion energy, and mixing rules follow Appendix A. The contact expression uses A.7, including the squared denominator in its middle term. C1 is the reciprocal specified by A.11.

Hard-sphere energy is rearranged in terms of density-independent moment ratios. This removes divisions by zero density. Contact logarithms use `log1p` to retain dilute-limit precision.

An internal forward differentiation type computes temperature and unconstrained composition derivatives. Pressure is also calculated explicitly from the density derivative formulas. Differentiating that pressure supplies the mechanical slope.

Density inversion samples and refines pressure extrema, partitions the packing-fraction domain, and solves bracketed roots with safeguarded Newton steps. The upper packing fraction is just below π/(3√2). Numerical tolerances include an allowance for cancellation in dense states at very small pressures.

Pure saturation brackets equality of Gibbs energy between the outer density branches. General binary coexistence uses damped Newton iterations with finite-difference Jacobians, regularized fallback steps, logarithmic density variables, a logistic vapor composition, and multiple parameter-derived initial estimates. Logarithmic fugacity residuals remain defined at negative intermediate pressures.

These are finite numerical searches, not guarantees that every possible equilibrium of arbitrary parameter sets will be located. Unresolved calculations return `converged=false` and NaN numerical outputs. Invalid input dimensions, compositions, parameters, phase names, and packing fractions raise clear errors.

## Self-checks

Run the supplied checks with:

    julia --project=. test/runtests.jl

The tests include all 20 supplied public rows, pressure–density round trips, zero-density and dilute limits, independent finite-difference thermodynamic derivatives, extensive chemical-potential derivatives, component permutation, binary-to-pure limits, invalid inputs, pure saturation, and binary bubble-point closure.

Public values and fixture component parameters appear only in the test files. The EOS does not identify or dispatch on reference cases.

The public comparisons allow for displayed rounding and small differences in numerical constants used by the external reference. They are diagnostic assertions, not fitted corrections to the EOS.

## Delivery and review record

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. Static review checked coefficient transcription, unit conversions, derivative definitions, entropy references, interfaces, input validation, and convergence acceptance conditions against the supplied packet.

No tools, compilation, execution, or evaluator feedback were available during preparation. The supplied tests have not been run, and numerical test success is not claimed.