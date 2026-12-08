# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. Inputs are explicit component parameters. The implementation uses Julia standard libraries only and contains no component database or reference-case lookup in its calculation code.

The scientific basis is the supplied Gross Fortran source and Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI: 10.1021/ie0003887, particularly Appendix A.

## Loading and usage

From the project directory, start Julia with `julia --project=.` and run:

    using PCSAFT

    # N2 / CH4 parameters from the supplied public fixture.
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

    if s.converged
        println(s.rho_mol_m3)
        println(s.Z)
        println(s.lnphi)
        fixed = evaluate_pressure(
            298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij
        )
        println(fixed.P_Pa)
    else
        println(s.message)
    end

The entry file can also be loaded directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

A binary bubble-point example:

    b = bubble_point(
        330.0,
        [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2)
    )

    if b.converged
        println(b.P_Pa)
        println(b.y_vapor)
    else
        println(b.message)
    end

## Interfaces and units

The manifest `submission.toml` selects module `PCSAFT`, entry file `src/PCSAFT.jl`, and these functions:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

All component vectors have length one or two and share component order. The `kij` matrix is symmetric with zero diagonal. Compositions must be finite, nonnegative, and sum to one within `1e-8`; only roundoff-sized normalization discrepancies are corrected. Parameters `m`, `sigma_A`, and molar masses must be positive. `epsilon_K` may be zero to permit the non-attractive limiting case.

Temperature is in K, pressure in Pa, and molar density in mol/m³. Segment diameter is in angstrom, energy parameter is epsilon/k in K, and the required input molar mass is in g/mol. Output mass density is in kg/m³. Energies are J/mol and entropies J/(mol K).

Constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `k_B = R/N_A`, implicitly through the SI molar formulation
- Julia's mathematical pi

Number density in angstrom^-3 is molar density times `N_A * 1e-30`. Packing fraction and molar density are distinct throughout the implementation.

`evaluate_state` returns a named tuple containing:

- `rho_mol_m3`, `P_Pa`, and total `Z`
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`
- `lnphi`, one natural logarithm of a fugacity coefficient per component
- `Sres_TP_J_mol_K`, `Gres_TP_J_mol`, and `rho_mass_kg_m3`
- `dP_drho`, in Pa per (mol/m³)
- `converged` and `message`

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`. It accepts zero density and returns the exact limiting values P = 0, Z = 1, and Ares = 0. It can also evaluate mechanically unstable points: a finite negative pressure is an EOS result, not a stable-state claim.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, `residual`, and `message`. It also supports pure fluids and binary pure-composition endpoints.

Malformed inputs throw `ArgumentError`. Unsuccessful state or equilibrium searches return `converged=false`, a message, and NaN property fields. Every caller should check convergence.

## Residual-property conventions

Let `a = Ares/(R*T)` and let `a_T` denote its temperature derivative at fixed molar density and composition.

The returned quantities use:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres_J_mol_K = R*(-a - T*a_T)
    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_TP_J_mol = R*T*(a + Z - 1 - log(Z))

The required `Sres_J_mol_K` follows the equal-temperature-and-density ideal-gas reference identified by the supplied public table. The additional `Sres_TP_J_mol_K` uses an ideal gas at equal temperature and pressure, as in Appendix A.48. Consequently, `Gres_TP_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.

This distinction is observable in the public data: its entropy values satisfy `(Hres-Ares)/T - R*(Z-1)`, up to displayed rounding. The public field described as a compressibility factor is Z−1; this package always returns total Z.

Composition derivatives are taken with independent mole fractions internally, followed by the projection in A.33. Internal differentiation never renormalizes perturbed composition variables.

## Equations and numerical methods

The Helmholtz core contains the hard-sphere, chain, and dispersion contributions. Full-precision universal coefficients are taken from the supplied Fortran; the multipliers in its `bp` assignments are applied once.

The reciprocal missing from the printed right side of A.11 is included. Differentiating the full chain free energy automatically includes the direct chain-composition term omitted from printed A.35 and present in the Fortran implementation. A.38 is treated as a dispersion derivative despite its printed superscript.

A private scalar differentiation type propagates first and second derivatives. Pressure and its density derivative, temperature derivatives, and composition derivatives therefore derive from the same energy expression. Density-independent moment ratios and `log1p` avoid singular formulas at zero density.

Density calculations locate spinodals, partition the physical packing-fraction interval into increasing-pressure branches, and use safeguarded Newton/bisection refinement. The search combines dilute logarithmic sampling, dense linear sampling, and refinement of sampled slope minima.

For `phase="vapor"` the lowest mechanically stable density root is selected; `"liquid"` selects the highest. If there is only one admissible root, both select it. `"stable"` selects the root with the lowest residual Gibbs energy at the specified composition and pressure. This is homogeneous root selection, not global mixture stability analysis or a flash calculation.

Binary bubble points solve equality of pressure and both component fugacities. Unknowns are logarithmic liquid and vapor densities and the log ratio of vapor mole fractions. Newton iteration uses finite-difference Jacobians, bounded steps, and line searches. Initial guesses come from EOS isotherms, pure saturation where available, and an equal-composition coexistence calculation used solely as a seed. Accepted results must agree with the selected liquid and vapor density branches.

No association, polar, or temperature-dependent binary-interaction terms are included. There is no external thermodynamic implementation or runtime data access.

## Numerical limits

The physical density domain is `0 <= eta < pi/(3*sqrt(2))`. Root searches use an upper endpoint slightly inside this limit. Finite sampling and multiple initial guesses do not guarantee discovery of every root for extreme parameters.

State roots require pressure closure within `max(1e-7 Pa, 1e-10*P)`. Bubble acceptance requires logarithmic pressure and fugacity residuals below `1e-7` and relative liquid/vapor density separation above `1e-4`. Thus very near-critical coexistence is intentionally reported as unsuccessful when distinct phases cannot be resolved. Extremely low saturation pressures can also be limited by cancellation in dense-phase pressure.

Successful equilibrium residuals establish a local coexistence solution; the implementation does not perform a global tangent-plane stability test.

## Self-checks and delivery status

Run the included checks with:

    julia --project=. test/runtests.jl

Or use Julia's standard package test runner:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests include all 20 supplied public states, an independent Carnahan–Starling hard-sphere limit, the zero-density limit, pure-component endpoints, input validation, component permutation, pressure round trips, independent finite-difference derivative checks, caloric identities, and pure/binary coexistence residuals. Rounded public reference data are confined to `test/public_reference.csv`; tolerances account for display precision and numerical constant differences.

Final delivery: the manifest is `submission.toml` and the entry file is `src/PCSAFT.jl`. A reasoning-based review of equations, units, derivative conventions, interface fields, and failure paths was performed. Under the frozen tool-free envelope, compilation and all numerical tests remain unexecuted; no passing test results are claimed.