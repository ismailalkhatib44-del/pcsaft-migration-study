PCSAFT is a self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. It follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, particularly Table 1 and Appendix A. Association and explicit polar contributions are outside scope.

The interoperability manifest is submission.toml. Its entry file is src/PCSAFT.jl, module PCSAFT. Production code uses only Julia Base. Tests use the Test standard library. Julia 1.9 or later is supported.

Run from the project directory:

    julia --project=. -e 'using PCSAFT'
    julia --project=. test/runtests.jl

Alternatively, include src/PCSAFT.jl and use .PCSAFT. No package download or external thermodynamic library is required.

A homogeneous-state example:

    using PCSAFT
    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.03]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    state = evaluate_state(T, P, x, m, sigma_A, epsilon_K,
                           masses, kij, "stable")
    if state.converged
        println(state.rho_mol_m3)
        println(state.lnphi)
        check = evaluate_pressure(T, state.rho_mol_m3, x, m,
                                  sigma_A, epsilon_K, kij)
        println(check.P_Pa)
    else
        println(state.message)
    end

An isothermal binary bubble-point example:

    bubble = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
        [44.0956, 86.1754], zeros(2, 2)
    )
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    else
        println(bubble.message)
    end

All parameter vectors follow the same component order. Temperature is in K, pressure in Pa, and molar density in mol/m3. sigma_A is in angstrom, epsilon_K is epsilon/k in K, and the explicitly named molar_mass_g_mol argument is in g/mol. Returned mass density is in kg/m3, energies in J/mol, and entropies in J/(mol K). The constants are R = 8.31446261815324 J/(mol K) and N_AV = 6.02214076e23 mol^-1; the corresponding Boltzmann constant is R/N_AV. Molecular number density in angstrom^-3 is rho_mol_m3*N_AV*1e-30.

The required interfaces are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Every result is a NamedTuple with converged and message. Invalid inputs raise ArgumentError. Numerical failures return converged=false and NaN-valued required numerical fields. Check converged before using a result.

evaluate_state returns rho_mol_m3, Z, Ares_J_mol, Hres_J_mol, Sres_J_mol_K, and lnphi. Additional fields are rho_mass_kg_m3, Sres_PT_J_mol_K, Gres_J_mol, P_Pa, and pressure_residual_Pa. Fugacity coefficients can be obtained with exp.(state.lnphi); logarithms are returned directly to avoid exponential overflow.

evaluate_pressure returns P_Pa, Z, and Ares_J_mol. Its density can be zero, in which case P=0, Z=1, and Ares=0. A negative EOS pressure at a specified positive density is allowed and is not itself a numerical failure.

bubble_point requires two components and returns P_Pa, normalized y_vapor, rho_liquid_mol_m3, rho_vapor_mol_m3, and equilibrium diagnostics. An exactly pure liquid composition invokes pure-fluid saturation and preserves the two-component output ordering. A critical or supercritical endpoint without distinguishable saturation phases returns a failure.

The full compressibility factor Z is returned. The supplied public reference's displayed compressibility field was Z-1; the test fixture uses the supplied reconstructed Z values.

Let a=Ares/(RT). Temperature derivatives below hold molar density and composition fixed. The implementation uses:

    Z = 1 + rho * da/drho
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres_J_mol_K = R*(-T*da/dT - a)
    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

Sres_J_mol_K follows the equal-temperature-and-density residual entropy convention consistent with the supplied public values. Sres_PT_J_mol_K follows the equal-temperature-and-pressure convention of Appendix A.48. Helmholtz residual energy uses the equal-density ideal-gas reference. Enthalpy uses the ideal-gas enthalpy at the same temperature. These distinctions matter when combining residual quantities.

The core evaluates hard-chain and first- and second-order dispersion Helmholtz contributions. Analytic pressure is used during density searches. Internal forward differentiation supplies temperature and unconstrained composition derivatives. Composition is normalized only at the public input boundary, never inside a composition derivative. Differentiating the base chain expression includes the explicit chain-composition term omitted from printed equation A.35. No compound-name lookup or public-case identification appears in production code.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8; accepted roundoff is normalized. Positive segment numbers below one are allowed. Segment sizes, energy parameters, temperature, and molar masses must be finite and positive. State pressure must be positive. kij must be finite, symmetric within numerical tolerance, and have a zero diagonal. No arbitrary sign restriction is imposed on its off-diagonal elements.

Density searches use packing fraction eta below pi/(3*sqrt(2)), with a small numerical margin at the upper search boundary. A logarithmic dilute grid and dense grid are supplemented with pressure-slope extrema and spinodal refinement. Pressure roots are bracketed and refined; mechanically unstable roots are excluded within numerical tolerance. Vapor selects the lowest-density admissible root, liquid the highest, and stable the minimum molar Gibbs energy among homogeneous roots at the specified composition. If only one admissible root exists, both explicit branch requests select it.

The stable option does not perform a global mixture phase-split calculation. Bubble calculations solve equality of both component fugacities using positive pressure and a normalized vapor composition, damped Newton iterations, and multiple starting estimates. Pure saturation calculations supply initial estimates where available. Acceptance requires distinct phases and small fugacity and pressure residuals. Multiple coexistence solutions, extreme parameters, and states extremely close to criticality can remain unresolved; such calculations report failure rather than an asserted equilibrium.

At pressure-specified states, reported Z is P/(rho*R*T). The independently reconstructed EOS pressure is checked and its difference is reported. Density-root acceptance uses a pressure tolerance of max(1e-7 Pa, 3e-8*P), allowing for cancellation in low-pressure dense-liquid states.

The tests contain all 20 supplied public rows, along with pressure reconstruction, thermodynamic identities, finite-difference checks of density and temperature derivatives, chemical potentials from total Helmholtz energy, dilute limits, identical-component reduction, component permutation, zero-composition behavior, bubble equilibrium, pure saturation endpoints, and invalid inputs. Reference comparisons allow printed precision and small source-constant differences. Reference fixtures are used only for tests.

Delivery note: submission.toml identifies src/PCSAFT.jl and the three required functions. Equation, unit, interface, and numerical-safeguard reviews were performed by reasoning from the supplied packet. No tools, compilation, or numerical tests were run during the frozen tool-free attempt. The included tests are prepared checks, not claimed passing results.