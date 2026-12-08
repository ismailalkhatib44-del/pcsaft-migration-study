# FrozenPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit component parameters and Julia standard libraries. Association and polar terms are outside scope.

## Use

From this directory, start Julia with `julia --project=.` and run:

    using FrozenPCSAFT

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    masses = [44.0956, 86.1754]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(300.0, 1.0e6, x, m, sigma, epsilon,
                           masses, kij, "stable")

    if state.converged
        pressure = evaluate_pressure(300.0, state.rho_mol_m3,
                                     x, m, sigma, epsilon, kij)
        fugacity_coefficients = exp.(state.lnphi)
    end

    bubble = bubble_point(300.0, x, m, sigma, epsilon, masses, kij)

All component vectors use the same order. Compositions must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized. `kij` must be symmetric with a zero diagonal. Segment numbers and diameters must be positive; energy parameters may be zero. Molar masses must be positive.

Inputs are temperature in K, pressure in Pa, molar density in mol/m3, segment diameter in angstrom, energy parameter epsilon/k in K, and molar mass in g/mol. Outputs use Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Zero density is supported by the fixed-density interface.

## Results and conventions

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density, calculated pressure, packing fraction, residual Gibbs energy, and pressure-reference entropy.

Writing a = Ares/(RT), the thermodynamic definitions are:

- Z = 1 + rho * da/drho.
- Hres = RT * (-T * da/dT + Z - 1).
- Sres_J_mol_K = R * (-T * da/dT - a), with the ideal gas at the same temperature and density.
- Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z), with the ideal gas at the same temperature and pressure.
- Gres_J_mol = RT * (a + Z - 1 - log(Z)).

Temperature derivatives hold density and composition fixed. Required entropy follows the density-reference convention consistent with the supplied frozen public values. The additional pressure-reference entropy follows equations A.47–A.50 and the supplied Fortran H_EOS routine.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. It evaluates the homogeneous EOS even when the specified density is mechanically unstable or produces negative pressure.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Pure inputs and exact binary endpoints use a pure saturation calculation. Check convergence before using any returned state or bubble point.

## Scientific and numerical implementation

The energy model follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, and the supplied Gross Fortran routines. Universal coefficients retain the supplied Fortran precision. The reciprocal correction to equation A.11 is included.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and kB = R/NA. Internal molecular number density is expressed in angstrom^-3.

Internal forward differentiation obtains energy gradients and Hessians. Fugacity derivatives include unconstrained composition derivatives and the direct chain composition term. The same energy expression supplies pressure and caloric properties.

Density calculations locate spinodals on a logarithmic and uniform packing-fraction grid and refine pressure roots within monotonic intervals. Only mechanically stable roots below the close-packing limit are selected. `"vapor"` selects the lowest density root, `"liquid"` the highest, and `"stable"` the root with minimum Gibbs energy among detected mechanically stable homogeneous roots at the specified composition. This selection does not perform a global mixture stability or flash calculation.

The binary bubble solver uses damped Newton iteration with analytic Jacobians, multiple initial guesses, and equal pressure and component fugacities. A homogeneous degenerate solution is rejected. Phase separation is assessed using packing fraction, accommodating large differences in molecular size.

Finite sampling can miss exceptionally narrow spinodal intervals near a critical point. Critical degeneracy, numerical overflow, or unsuccessful iteration produces a clear error or `converged=false`. Failed root and bubble results contain NaN physical values and an explanatory message.

## Verification and delivery

Run the supplied checks with:

    julia --project=. test/runtests.jl

Alternatively use `julia --project=. -e 'using Pkg; Pkg.test()'`.

Tests cover all 20 frozen public states with tolerances for displayed precision, pressure round trips, Gibbs and fugacity identities, independent density and temperature differences, component permutation, the ideal-gas and zero-dispersion limits, bubble fugacity closure, pure endpoints, and invalid inputs. Public rows and named fixtures occur only in the test directory; runtime calculations do not identify cases or use reference lookups.

Delivery manifest: `submission.toml`. Entry file: `src/FrozenPCSAFT.jl`. Final checks were reasoning-based reviews of equations, derivative coordinates, conversions, interfaces, and failure reporting. Compilation and tests were not executed under the frozen tool-free envelope.