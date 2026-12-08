# PCSAFTModern

Self-contained Julia implementation of non-associating Gross–Sadowski PC-SAFT for one or two components. Only Julia standard libraries are used. Component names, parameter databases, and reference-case recognition are absent from the implementation.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFTModern.jl`. Julia 1.9 or newer is required.

## Usage

From the project directory:

    julia --project=. examples/basic.jl

Load with `using PCSAFTModern`, or include the manifest entry file and use `.PCSAFTModern`.

The three interfaces are:

    evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    bubble_point(T, x_liquid, m, sigma, epsilon, mass, kij)

Inputs use K, Pa, mol/m³, segment diameter in Å, epsilon/k in K, and molar mass in g/mol. Component vectors share an order. Mole fractions must be finite, nonnegative, and sum to one within 1e-8; roundoff within that tolerance is normalized. Parameters and molar masses must be positive. `kij` must be finite, symmetric, and have zero diagonal.

Results are named tuples. State results contain `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Fugacity coefficients can be obtained with `exp.(result.lnphi)`. Additional outputs include mass density in kg/m³, pressure closure, and pressure derivative.

Fixed-density results contain `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density gives the exact ideal-gas limit. A negative calculated pressure is permitted for a specified density and does not assert phase stability.

Bubble results contain `P_Pa`, normalized `y_vapor`, both molar densities, `converged`, and fugacity and pressure residuals. The function requires two components and supports pure-composition endpoints.

Invalid inputs throw descriptive exceptions. Unresolved state or equilibrium searches return `converged=false`, NaN required outputs, and an explanation. Always inspect `converged`.

## Thermodynamic conventions

The gas constant is exactly the contract value, R = 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. Internal molecular number density is in Å⁻³ and equals molar density times N_A times 1e-30. Julia's π is used.

`Z` is the full compressibility factor, including its ideal contribution of one.

Ares is residual molar Helmholtz energy relative to the ideal gas at the same temperature and density. Hres is residual molar enthalpy relative to the ideal gas at the same temperature.

The supplied public entropy numbers use the same-density ideal reference:

    Sres = (Hres - R*T*(Z-1) - Ares) / T

Accordingly, `Sres_J_mol_K` follows that convention. The paper also specifies the pressure-reference entropy in A.48; this is separately returned as:

    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)

`Gres_J_mol` uses the same-temperature, same-pressure ideal reference and satisfies both:

    Gres = Hres - T*Sres_TP
    Gres = R*T*sum(x .* lnphi)

All residual properties vanish in the ideal-gas limit. Absolute ideal-gas caloric properties are outside scope.

## Scientific implementation

The implementation follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, especially Appendix A, together with the supplied `PC_SAFT_PROP.f`.

The hard-sphere expression is algebraically factored to remove divisions by density. Contact values use the squared denominator in Appendix A.7. Dispersion uses the supplied Fortran's full-precision coefficients, Lorentz–Berthelot mixing, and the inverse required by the documented A.11 correction.

A small internal forward differential algebra differentiates one residual Helmholtz function. It supplies exact first and second derivatives of the implemented expressions to floating-point accuracy. Pressure, temperature derivatives, and independent composition derivatives therefore share one thermodynamic model. The explicit chain-composition term is included automatically. Chemical potentials use the composition Euler correction before conversion to ln(phi).

This also removes the legacy uninitialized caloric outputs, COMMON blocks, fixed component arrays, and inconsistent entropy/Gibbs calculation.

## Phase selection and numerical limits

Density calculations bracket stationary points of the isotherm, solve pressure on increasing intervals, and check pressure closure and mechanical stability. `"vapor"` selects the lowest stable density root; `"liquid"` selects the highest. When only one root exists, both select that root.

`"stable"` selects minimum molar Gibbs energy among the mechanically stable homogeneous roots at the supplied composition. It does not perform a mixture flash or a global composition-stability test.

The packing fraction is restricted below π/(3√2). Spinodals are located with a logarithmic and linear scan followed by refinement. Extremely narrow near-critical features can exceed the scan resolution.

The bubble solver enforces both component fugacity equalities using damped Newton iterations in log-pressure and vapor composition log-ratio. It uses multiple parameter-derived starting points and pure saturation calculations where available. Finite differences are used only for this outer equilibrium solver's Jacobian. Identical homogeneous phases are rejected; an accepted bubble point must have a relative liquid/vapor density separation greater than 1e-5. Near-critical states, extreme parameters, or multiple competing phase equilibria may return an unsuccessful search. A converged bubble result establishes local VLE closure, not global stability against additional phases.

## Checks and submission note

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

They cover all 20 supplied public states, ideal limits, invalid inputs, pressure and caloric derivative identities, component chemical potentials, permutation invariance, binary bubble fugacity equality, and a pure endpoint.

No shell, compiler, or test tools were used in this frozen attempt. These executable checks are provided but have not been run. The completed reasoning review checked coefficient indexing, density and energy units, zero-density algebra, independent composition differentiation, the A.11 inverse, entropy-reference differences, phase-root selection, and rejection of trivial bubble solutions.