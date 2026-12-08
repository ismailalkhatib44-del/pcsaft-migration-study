# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

Load the project with `julia --project=.` and then:

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, [0.5, 0.5],
        m, sigma, epsilon, mw, kij, "stable",
    )

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, [0.5, 0.5],
        m, sigma, epsilon, kij,
    )

    bubble = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon, mw, kij,
    )

Check `converged` before using a result. Invalid inputs raise an error. An unsuccessful state or coexistence calculation returns `converged=false`, a message, and NaN result fields.

## Inputs and conventions

All external quantities use SI: temperature K, pressure Pa, molar density mol/m3, mass density kg/m3, energy J/mol, and entropy J/(mol K). The explicit exceptions are `sigma_A`, in angstrom, and the contract's molar mass input, in g/mol. `epsilon_K` means epsilon divided by Boltzmann's constant.

Compositions must be finite, nonnegative vectors with a positive sum; the interface normalizes them. Parameter vectors must have matching lengths of one or two. Positive segment counts below one are supported. The interaction matrix must be finite and symmetric with a zero diagonal. Symmetry and diagonal checks allow rounding differences of approximately 1e-12.

The gas constant is exactly the contract value, R = 8.31446261815324 J/(mol K). Avogadro's constant is N_A = 6.02214076e23 mol^-1. Internally, molecular number density in angstrom^-3 is molar density times N_A times 1e-30. Boltzmann's constant is consequently R/N_A.

`Z` is the total compressibility factor, including its ideal contribution of one. `Ares_J_mol` is residual Helmholtz energy at the state's temperature and density. `Hres_J_mol` is the residual enthalpy.

The supplied public entropy values use the fixed-density residual entropy convention. Accordingly, the required field `Sres_J_mol_K` is:

    Sres_density / R = -T * da/dT - a

Here a = Ares/(R*T), and its temperature derivative holds molar density and composition fixed. The additional field `Sres_TP_J_mol_K` supplies the residual entropy relative to an ideal gas at the same temperature and pressure:

    Sres_TP = Sres_density + R * log(Z)

This is the Appendix A.47–A.48 conversion. Both conventions are exposed explicitly. `Gres_J_mol` uses the same-temperature, same-pressure convention. The identities are:

    Hres = Ares + T*Sres_density + R*T*(Z - 1)
    Gres = Hres - T*Sres_TP
    sum(x .* lnphi) = Gres / (R*T)

`phi` and `lnphi` are component fugacity coefficients and their natural logarithms at the calculated temperature and pressure. `lnphi` remains the preferred representation when coefficients are very large.

## Scientific and numerical implementation

The source implements the hard-chain and dispersion Helmholtz energies from Gross and Sadowski, “Perturbed-Chain SAFT,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. It uses Table 1 coefficients, temperature-dependent diameters, Lorentz–Berthelot combining rules with the explicit interaction matrix, and Appendix A's mixture formulas.

A small forward differentiation implementation calculates density, temperature, and unconstrained composition derivatives of the same Helmholtz expression. Pressure, caloric quantities, and chemical potentials therefore share one thermodynamic potential. Composition derivatives are taken before normalization constraints, and include derivatives of the explicit hard-chain composition weights.

The hard-sphere Helmholtz expression is rearranged to avoid divisions by density or packing fraction. Fixed-density evaluation includes the exact zero-density limit. Packing fractions at or above sphere close packing are rejected.

Pressure roots are bracketed using logarithmic and linear packing-fraction grids, refined by bisection, and checked for positive isothermal pressure slope. `"vapor"` selects the lowest retained density; `"liquid"` selects the highest. `"stable"` selects minimum molar Gibbs energy among retained homogeneous roots. With a single retained root, all three choices select that root. This homogeneous selection does not perform a global mixture phase-stability analysis.

Bubble points solve equality of pressure and chemical potentials directly in logarithmic phase densities and vapor composition. Damped Newton iteration, finite-difference Jacobians, regularization fallback, and several parameter-based starts are used. Starting estimates are discarded after initialization; reported values come entirely from PC-SAFT. Successful results must have distinct densities, positive pressures, mechanically stable phases, small equilibrium residuals, and the appropriate liquid/vapor pressure branches.

Pure compositions use the corresponding saturation solve. A supercritical pure fluid, a missing bubble point, or unsuccessful numerical search returns failure. Finite root scans and multiple starts cannot guarantee discovery of every solution arbitrarily close to a critical point or for extreme parameters. Association, polar contributions, solid equilibria, and global liquid-liquid stability calculations are outside scope.

## Self-checks

Run the supplied tests with:

    julia --project=. test/runtests.jl

The tests cover all 20 public density/Z/caloric states, six public fugacity states, nine binary bubble points, thermodynamic identities, pressure inversion, composition normalization, the zero-density limit, and input rejection. Reference values appear only in tests and do not participate in implementation or initialization.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`. A reasoning-based review checked equation transcription, SI conversions, independent composition derivatives, entropy conventions, phase selection, endpoint behavior, and convergence reporting. Compilation and numerical tests were not executed because this submission was prepared under the frozen tool-free envelope.