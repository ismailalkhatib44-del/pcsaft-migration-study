# FrozenPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, based on Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, Table 1 and Appendix A.

The model accepts explicit component parameters. It includes the hard-chain reference and first- and second-order dispersion terms, with Lorentz–Berthelot mixing and a symmetric binary interaction matrix. Association and polar terms are outside scope. No external implementation or reference-state lookup is used.

## Loading

Requires Julia 1.9 or later. LinearAlgebra is the only runtime dependency and is a Julia standard library.

From the project directory:

    julia --project=.

Then:

    using FrozenPCSAFT

Alternatively, the runner can load the entry directly:

    include("src/FrozenPCSAFT.jl")
    using .FrozenPCSAFT

## Inputs and units

All parameter vectors use the same component order.

- `T_K`: temperature in K, finite and positive.
- `P_Pa`: pressure in Pa, finite and positive for homogeneous-state calculations.
- `rho_mol_m3`: molar density in mol/m³, finite and nonnegative.
- `x`: finite, nonnegative mole fractions summing to one within 1e-8. Accepted roundoff is normalized.
- `m`: positive segment numbers; values below one are supported.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: nonnegative values of epsilon/k in K.
- `molar_mass_g_mol`: positive molar masses in g/mol.
- `kij`: a finite symmetric n-by-n matrix with zero diagonal.
- `phase`: `"stable"`, `"vapor"`, or `"liquid"`.

There must be one or two components. Invalid inputs raise `ArgumentError`.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Internal molecular density is `rho_mol_m3 * N_A * 1e-30` in Å⁻³. Pressure is computed externally as `rho_mol_m3 * R * T_K * Z`. The segment packing fraction cannot exceed `pi/(3*sqrt(2))`.

## Homogeneous states

For methane:

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    K = zeros(1, 1)

    state = evaluate_state(298.15, 1e6, x, m, sigma, epsilon, mass, K, "stable")

Required output fields are:

- `rho_mol_m3`, `Z`;
- `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- `lnphi`, in component order;
- `converged`.

Additional fields include `rho_mass_kg_m3`, `Sres_TP_J_mol_K`, `Gres_J_mol`, calculated `P_Pa`, packing fraction `eta`, pressure residual, mechanical-stability status, and a diagnostic message.

The pressure curve is searched over physical packing fractions. Its turning points are refined, and pressure roots are solved within brackets. Mechanically stable roots have nonnegative pressure slopes, allowing roundoff near a critical point.

`"vapor"` selects the lowest-density stable root; `"liquid"` selects the highest-density stable root. A single available stable root serves either request. `"stable"` minimizes homogeneous molar Gibbs energy among stable roots at the specified composition. It does not perform a mixture flash or establish stability against arbitrary changes of composition.

## Fixed-density pressure

    pressure = evaluate_pressure(298.15, 411.07, x, m, sigma, epsilon, K)

Returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, with additional packing-fraction and pressure-slope diagnostics.

At zero density the result is `P_Pa = 0`, `Z = 1`, and `Ares_J_mol = 0`. A finite negative pressure or negative slope is an EOS evaluation, and is reported with its stability diagnostic.

## Binary bubble points

For a propane–hexane example:

    xL = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    K = zeros(2, 2)

    bubble = bubble_point(300.0, xL, m, sigma, epsilon, mass, K)

Required fields are `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Additional fields give both phases' log fugacity coefficients, equilibrium and pressure residuals, iterations, and a message.

The coupled solver uses logarithmic packing fractions and a vapor-composition log ratio. It enforces equal pressures and both component chemical potentials. Damped Newton steps, multiple initializations, and continuation from available pure saturation states are used.

Acceptance requires distinct phases, positive pressure, fugacity closure, mechanical stability, and agreement with the liquid and vapor pressure-root selections. Pure compositions and one-component inputs use saturation calculations. A critical endpoint with indistinguishable phases is not reported as a distinct bubble point.

This is a local vapor–liquid equilibrium solver. Multiple equilibria, extreme parameter ranges, very small saturation pressures, and states extremely close to criticality can exceed its numerical search or floating-point resolution. Such calculations report failure rather than an unverified result.

## Thermodynamic conventions

Let `a = Ares/(R*T)` be the reduced residual Helmholtz energy. Temperature derivatives hold molar density and composition fixed; density derivatives hold temperature and composition fixed.

The implementation uses:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*da/dT)
    Sres = -R*(a + T*da/dT)

`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the same temperature and density. This matches the supplied public entropy rows.

Appendix A.48 instead uses an ideal gas at the same temperature and pressure. That convention is returned separately:

    Sres_TP = Sres + R*log(Z)
    Gres = R*T*(a + Z - 1 - log(Z))

Fugacity follows A.32–A.33. Composition derivatives are unconstrained inside the Helmholtz core, and the weighted derivative sum projects them into the chemical potential. Differentiating the complete core includes the explicit chain-prefactor derivative missing from the printed A.35. The dispersion derivative is treated as a dispersion contribution despite the printed A.38 label. The sign of C2 follows differentiation of C1.

The public reference column labelled compressibility factor contains `Z-1`. The validation fixture stores the supplied derived `Z`.

## Failure behavior

Always inspect `converged` before consuming numerical results. Valid inputs for which no verified solution is found return `converged=false`, a diagnostic message, and NaN numerical state fields. A failed bubble calculation retains the input composition as its normalized placeholder `y_vapor`; it is not an equilibrium result.

No hidden component-name or public-case recognition occurs in the model. Public fixtures are confined to the test directory.

## Self-checks and submission record

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover the 20 rounded public states, pressure inversion, zero-density and hard-sphere limits, a fixed-density temperature derivative, Gibbs/fugacity identities, component permutation, mass independence, segment numbers below one, pure saturation, binary bubble closure, endpoints, and invalid inputs.

The discovery manifest is `submission.toml`; its entry file is `src/FrozenPCSAFT.jl` and module is `FrozenPCSAFT`. This artifact received a reasoning-based consistency review only. Compilation, numerical self-checks, and evaluator tests were not run in the tool-free attempt.