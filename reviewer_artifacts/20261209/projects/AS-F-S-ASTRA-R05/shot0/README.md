# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries only.

The interoperability manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`. Load the package with `using PCSAFT` under this project, or include the entry file and use `.PCSAFT`.

## Usage

Start Julia with `julia --project=.`.

    using PCSAFT

    m = [1.2414, 1.0000]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    molar_mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 8.0e6, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "stable")
    @assert s.converged
    s.rho_mol_m3, s.Z, s.lnphi

    p = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma_A, epsilon_K, kij)

Binary bubble point example, using propane and n-hexane:

    b = bubble_point(330.0, [0.4, 0.6],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))
    if b.converged
        println((b.P_Pa, b.y_vapor))
    else
        println(b.message)
    end

All results are named tuples. Check `converged` before consuming numerical results. Failed searches return `converged=false`, NaN required outputs, and a message. Invalid inputs raise an exception.

## Inputs, outputs, and references

Temperature is K, pressure Pa, and molar density mol/m³. `sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and the explicitly named `molar_mass_g_mol` input is in g/mol. Mass density is returned in kg/m³. Energies are J/mol and entropies J/(mol K).

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol⁻¹. Number density in angstrom⁻³ is molar density multiplied by Avogadro's constant and 1e-30.

Parameter vectors must have matching lengths of one or two. Parameters and molar masses must be finite and positive; m need not be an integer or exceed one. Compositions must be finite, nonnegative, and sum to one within 1e-8. Only this rounding tolerance is normalized away. Pure endpoints and absent components are supported. The interaction matrix must be finite, symmetric, and have a zero diagonal; roundoff up to 1e-12 is tolerated.

The homogeneous-state entropy convention follows the supplied public reference table:

- `Ares_J_mol` is the residual Helmholtz energy relative to an ideal gas at the same temperature and density.
- `Hres_J_mol` is residual enthalpy; ideal-gas enthalpy depends only on temperature.
- `Sres_J_mol_K` is residual entropy relative to an ideal gas at the same temperature and density.
- `Sres_TP_J_mol_K` is the Appendix A.48 entropy relative to an ideal gas at the same temperature and pressure. It equals `Sres_J_mol_K + R*log(Z)`.
- `Gres_TP_J_mol` and `lnphi` use the same-temperature, same-pressure ideal-gas reference.
- `Z` is the full compressibility factor, not the displayed Z−1 in the public table.

In particular,

    Hres = Ares + T*Sres + R*T*(Z - 1)
    Gres_TP = Hres - T*Sres_TP
    sum(x .* lnphi) = Gres_TP/(R*T)

The distinction between the two entropy references is necessary: adding R log(Z) to the required entropy would disagree with the supplied public values.

## Equations and numerical methods

The scientific source is the supplied Gross and Sadowski paper, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887: Table 1 and Appendix A.3–A.19 define the implemented Helmholtz energy. Lorentz–Berthelot combining rules and the complete double mixture sums are used.

All thermodynamic derivatives are obtained from that Helmholtz energy through the included second-order forward differentiation arithmetic. This includes temperature-dependent diameters, unconstrained composition derivatives, and explicit composition factors in the chain term. The squared denominator of the contact-value term is taken from Appendix A.7. Differentiating the energy directly also retains the explicit chain-weight derivative omitted in the printed A.35 expression.

A moment-ratio form of the hard-sphere energy and `log1p` avoid density divisions and cancellation at zero density. The fixed-density API therefore supports rho = 0 with Z = 1 and Ares = 0.

Density inversion brackets mechanical spinodals, subdivides the isotherm into monotonic intervals, and applies safeguarded Newton iteration. A logarithmic and uniform packing-fraction mesh, augmented by local derivative-extremum searches, resolves dilute and narrow near-critical intervals. Returned roots have positive dP/drho. The density domain ends below pi/(3 sqrt(2)) packing fraction.

`"vapor"` selects the lowest-density mechanically stable root, `"liquid"` the highest, and `"stable"` the root with minimum Gibbs energy at the specified composition. With a single root, all three requests return it. This homogeneous-root selection is not a mixture flash or a global composition-stability test.

The bubble solver enforces equal pressure and both component chemical potentials using logarithmic densities and vapor composition. It uses damped Newton iteration with regularized fallback steps and multiple physical initial estimates. Finite differences are used only for this nonlinear solver's Jacobian, not for thermodynamic properties. Pure-component coexistence provides endpoint solutions and initial estimates. Final checks require distinct phases, positive mechanical slopes, outer liquid/vapor density branches, and fugacity closure.

## Limits and diagnostics

Only hard-chain and dispersion contributions are included. Association, polar contributions, ideal-gas heat capacities, solid equilibria, and multiphase flash calculations are outside scope.

Bubble results are checked liquid-vapor coexistence solutions. Arbitrary interaction parameters can also produce liquid-liquid or three-phase equilibria; no global tangent-plane stability certification is claimed. Exact critical coalescence is not reported as a distinct bubble point. A difficult or unresolved search returns failure rather than a same-phase solution.

Computations use Float64. Density-root acceptance allows an absolute pressure residual of 2e-5 Pa or relative residual of 2e-8, whichever is larger, because dense-liquid attractive and repulsive pressures can nearly cancel. Homogeneous results expose the actual pressure residual and all resolved mechanically stable density roots. Extremely low saturation pressures, extreme parameters, or nearly coalescent phases can exceed numerical resolution.

## Self-checks and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

They cover all 20 supplied public states, zero-density and dilute limits, pressure and temperature derivative consistency, chemical potentials independently differentiated from extensive Helmholtz energy, component-order invariance, thermodynamic identities, density branches, binary and endpoint coexistence, and input rejection.

This submission was prepared under the frozen tool-free envelope. No compiler or tests were executed. Reasoning-based review checked the Table 1 transcription, SI conversions, zero-density algebra, derivative arithmetic, entropy reference convention, fugacity projection, branch selection, and failure reporting. The manifest, entry file, sources, documentation, and executable self-checks are included in full.