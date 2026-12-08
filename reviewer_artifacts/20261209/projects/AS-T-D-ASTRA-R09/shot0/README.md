# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. All component parameters are explicit inputs. The implementation uses Julia Base only; the tests use the standard-library Test module.

The evaluator entry points are declared in `submission.toml`. The entry file is `src/TitanPCSAFT.jl`, and the module is `TitanPCSAFT`.

## Loading and usage

Use Julia 1.9 or later. From the project directory, start `julia --project=.` and load the package:

    using TitanPCSAFT

Alternatively, include the entry file directly:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

Example parameters from the supplied Titan fixture:

    m = [1.2414, 1.0000]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    molar_mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

Evaluate a liquid state at 90 K and 1.5 bar:

    state = evaluate_state(
        90.0, 150000.0, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, "liquid"
    )

Recover its pressure at fixed molar density:

    pressure = evaluate_pressure(
        90.0, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
    )

Find a binary bubble point at a specified liquid composition:

    bubble = bubble_point(
        110.0, [0.1, 0.9], m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

Pure states use vectors of length one and a 1-by-1 zero interaction matrix:

    methane = evaluate_state(
        298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable"
    )

## Inputs and outputs

Temperature is in K, pressure in Pa, and molar density in mol/m3. Segment number `m` is dimensionless, `sigma_A` is in angstrom, and `epsilon_K` is epsilon/k in K. Input molar masses are in g/mol, as specified by the interface. Reported mass densities are in kg/m3.

All parameter vectors have the same component order. Compositions must be finite, nonnegative, and sum to one within 1e-10; only accepted roundoff is normalized. Segment numbers, diameters, energies, and molar masses must be finite and positive. Fractional segment numbers, including values below one, are supported. The finite `kij` matrix must be symmetric with zero diagonal, within a 1e-12 numerical tolerance.

`evaluate_state` returns:

- `rho_mol_m3`, `rho_mass_kg_m3`, and `Z`.
- `Ares_J_mol` and `Hres_J_mol`.
- `Sres_J_mol_K` and `Sres_PT_J_mol_K`, with conventions below.
- `lnphi`, in component order, and `converged`.
- `eta`, requested `phase`, `root_count`, and `pressure_residual_Pa`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density returns P = 0, Z = 1, and Ares = 0. It can return negative pressure or negative Z in a formal homogeneous EOS evaluation; this does not assert phase stability.

`bubble_point` requires two component entries and returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. It also returns the maximum log-fugacity residual and an iteration count. A zero liquid mole fraction invokes saturation of the remaining component.

## Thermodynamic conventions

Let `a = Ares/(R*T)` and let `a_T` denote its temperature derivative at fixed molar density and composition. The supplied `kij` is held constant in all derivatives.

The implementation uses:

- P = rho_mol R T Z.
- Hres/(R T) = -T a_T + Z - 1.
- Sres/(R) = -a - T a_T.
- Sres_PT = Sres + R log(Z).
- ln(phi_i) = a + Z - 1 + a_xi - sum(x_j a_xj) - log(Z).

`Ares_J_mol` uses an ideal gas at the same temperature and density. Enthalpy has the usual same-temperature ideal-gas reference.

The supplied public entropy values correspond to the same-temperature, same-density ideal-gas reference. Accordingly, that is the meaning of `Sres_J_mol_K`. The additional `Sres_PT_J_mol_K` uses the same-temperature, same-pressure reference of Gross–Sadowski Eq. A.48. Thus:

    Hres - T*Sres = Ares + R*T*(Z - 1)
    Hres - T*Sres_PT = R*T*sum(x .* lnphi)

`Z` is the full compressibility factor, not the Z-1 field displayed in the supplied public snapshots.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and kB = R/Avogadro's constant. One angstrom is 1e-10 m.

## Equations and numerical behavior

The core evaluates hard-chain and dispersion Helmholtz contributions and their analytic compressibility expressions. An internal forward-mode derivative type supplies temperature, density, and unconstrained composition derivatives. Composition is not normalized during those internal derivatives.

The implementation uses the universal coefficients from Gross–Sadowski Table 1 and the supplied source's equation corrections: the squared contact-function denominator, the reciprocal C1 expression, the negative sign in C2, and the explicit chain composition derivative missing from printed Eq. A.35. Differentiating the Helmholtz core includes the latter term automatically.

Moment ratios and `log1p` avoid the apparent zero-density singularities of the hard-sphere Helmholtz formula.

The density solver searches below the paper's close-packing limit, eta = pi/(3 sqrt(2)). It locates pressure turning points, refines sampled derivative minima, and solves on positive-compressibility intervals using safeguarded Newton steps and bisection.

- `"vapor"` selects the lowest admissible density.
- `"liquid"` selects the highest admissible density.
- `"stable"` selects the lowest molar Gibbs energy among homogeneous density roots at the supplied composition.

When only one root exists, all selectors may return it. These selectors do not constitute a mixture flash or a global composition-stability test.

The bubble solver enforces component fugacity equality with distinct phase densities. It uses logarithmic pressure, logistic vapor composition, multiple EOS-derived starts, and damped Newton iteration. Pure saturation calculations and low-pressure liquid fugacities provide initial estimates. Equal phase compositions are permitted when the phase densities differ, as for identical components.

Inputs are copied; calculations do not use mutable global state. No result is selected by a compound name, public case identifier, or fixture match.

Invalid inputs raise `ArgumentError` or `DomainError`. Failed roots or equilibrium calculations raise `ConvergenceError`. Successful results contain `converged=true`; failed calculations are never returned as successful states. Bubble convergence is not guaranteed when coexistence is absent, very close to a critical point, or numerically unresolved. Finite root-search resolution and floating-point cancellation remain practical limits.

Association, polar contributions, temperature-dependent interaction-parameter functions, heat capacities, transport models, and general flash calculations are outside this implementation's scope.

## Self-checks

Run the included checks with:

    julia --project=. test/runtests.jl

Alternatively, use the standard package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover all 20 supplied public rows, pressure-density round trips, finite-difference thermodynamic derivatives, chemical potentials from mole-number perturbations, entropy/Gibbs identities, component-order invariance, dilute and zero-density limits, invalid inputs, binary bubble closure, pure endpoints, and identical-component coexistence.

Public reference rows appear only in the test file. They are not used by the thermodynamic implementation. Test comparisons allow for displayed rounding and small implementation differences.

## Provenance and finalization record

Scientific basis: Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.

The supplied PC-SAFT-Titan Fortran implementation by Daniel Cordier and the supplied Cordier et al. (2021) Titan alkanofers paper informed the source review and examples. The nitrogen example uses the supplied Titan parameters, which differ from Gross–Sadowski's original nitrogen fit. The console library, incomplete association routine, and unrelated auxiliary correlations are not included.

Manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`.

Only reasoning-based equation, interface, unit, and structural checks were performed before freezing this submission. No tools, Julia execution, compilation, or numerical tests were available. The included self-tests have not been executed, and no evaluator results are claimed.