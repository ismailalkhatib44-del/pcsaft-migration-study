# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The equations follow Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran implementation. Association and polar contributions are outside scope.

## Loading and usage

From the project directory, start `julia --project=.` and run:

    using GrossPCSAFT

    m = [1.0, 2.002]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    s = evaluate_state(300.0, 2.0e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    s.converged || error(s.status)
    s.rho_mol_m3
    s.lnphi

    p = evaluate_pressure(300.0, s.rho_mol_m3,
                          x, m, sigma, epsilon, kij)

A binary bubble-point example:

    b = bubble_point(300.0, [0.5, 0.5],
                     [2.002, 3.0576], [3.6184, 3.7983],
                     [208.11, 236.77], [44.0956, 86.1754],
                     zeros(2, 2))
    b.converged || error(b.status)
    b.P_Pa
    b.y_vapor

The manifest can also be used directly without package installation:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

## Inputs and units

All interfaces use K, Pa, mol/m3, J/mol, and J/(mol K). Segment diameters `sigma_A` are in angstrom; segment energies `epsilon_K` are epsilon/k in K. The required molar-mass input is in g/mol; returned mass density is kg/m3.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and Julia's mathematical pi. Internally, molecular number density is molar density multiplied by Avogadro's constant and 1e-30. These constants replace the older rounded Fortran constants.

Parameter vectors must have equal lengths of one or two. Segment numbers and diameters must be positive; energies may be zero to represent a hard-chain limit. Masses must be positive. Mole fractions must be nonnegative and sum to one within 1e-8; only rounding-level normalization is applied. `kij` must be finite, symmetric, and have a zero diagonal. All component ordering is preserved.

Invalid inputs throw descriptive errors. Positive temperature and pressure are required for pressure-root calculations. Fixed-density evaluation accepts zero density and returns the exact ideal-gas limit. Packing fractions at or above the close-packing bound are rejected.

## Returned properties and entropy convention

`evaluate_state` returns the required density, Z, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, and `converged`. It also returns mass density, pressure, Gibbs energy, pressure residual, and root diagnostics. Fugacity coefficients can be obtained with `exp.(s.lnphi)`.

Let a = Ares/(RT), and let a_T denote its temperature derivative at fixed density and composition:

- Z = 1 + rho * a_rho.
- Ares = RT a.
- Hres = RT[-T a_T + Z - 1].
- `Sres_J_mol_K` = -R[a + T a_T], relative to an ideal gas at the same temperature and density.
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R log(Z), relative to an ideal gas at the same temperature and pressure.
- Gres = RT[a + Z - 1 - log(Z)].

The supplied public entropy values use the temperature-and-density reference. This is identifiable from Sres = (Hres - Ares)/T - R(Z - 1). The paper's equation A.48 instead uses the temperature-and-pressure reference. Both are exposed explicitly; the required `Sres_J_mol_K` field follows the public table. The identity Gres = Hres - T Sres uses `Sres_TP_J_mol_K`.

All quantities are residual contributions. Ideal-gas heat-capacity or absolute enthalpy/entropy models are not supplied.

## Numerical behavior

A single Helmholtz-energy implementation supplies all thermodynamic derivatives through a small internal second-order forward differential type. Temperature derivatives hold number density fixed. Composition derivatives are unconstrained partial derivatives before applying equation A.33. Zero mole fractions remain supported in homogeneous calculations.

Pressure roots are bracketed in packing fraction, supplemented by refined pressure extrema, and solved with safeguarded Newton iteration. Negative-slope roots are excluded. `"vapor"` selects the lowest-density remaining root, `"liquid"` the highest, and `"stable"` the minimum molar Gibbs-energy root at the supplied composition. With one root, all three selections return that root.

Here `"stable"` compares homogeneous density roots at fixed composition. It is not a global mixture phase-split or tangent-plane stability calculation.

Bubble calculations solve pressure equality and both component chemical-potential equalities. Variables enforce positive densities and positive normalized vapor compositions. Damped Newton iterations use numerical Jacobians of these residuals; their thermodynamic properties use forward differentiation. Parameter-dependent multiple starts are generated without compound-name lookups. Converged candidates must have distinct mechanically stable phases and match the outer pressure roots. Endpoint compositions use pure-fluid saturation.

Failure returns `converged=false`, a status message, and NaN result fields. The solvers are bounded numerical algorithms: exceptionally narrow critical regions, extremely small saturation pressures, or difficult phase topologies may remain unresolved. Bubble density ratios at or below 1.001 are rejected as unresolved phase coalescence rather than reported as a trivial equilibrium.

## Migration decisions

The implementation retains the source's full-precision dispersion coefficients and its Lorentz–Berthelot combining rules. It applies the documented inverse correction to equation A.11.

Density, temperature, and composition derivatives are generated from the energy expression, including the explicit chain-composition derivative. Factoring the hard-sphere expression and using `log1p` remove the density-zero divisions in the legacy formulas.

The Fortran demonstration driver, COMMON blocks, uninitialized caloric outputs, implicit variable typing, inconsistent demonstration argument order, and unconstrained density Newton loop are replaced by explicit validated interfaces. All working arrays are local to a call.

## Checks

Run the included tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests cover the independent Carnahan–Starling limit, zero density, finite-difference thermodynamic identities, pressure round trips, component permutation, zero fractions, Gibbs/fugacity consistency, all 20 supplied rounded public rows, bubble pressure and fugacity balances, pure endpoint saturation, and input rejection. Public fixture values occur only in tests.

Final delivery note: `submission.toml` identifies `src/GrossPCSAFT.jl` and module `GrossPCSAFT`. Reasoning-based review checked equation transcription, coefficient scaling, SI conversion, derivative constraints, entropy references, root selection, and rejection of homogeneous bubble solutions. No tools, compiler, or tests were executed during this frozen tool-free attempt; the included tests are available for the runner.