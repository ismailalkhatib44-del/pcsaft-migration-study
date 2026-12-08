# FrozenPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. It accepts explicit component parameters and uses only Julia Base in the implementation and the Test standard library in its tests. Association and polar contributions are outside this model.

The manifest is `submission.toml`. Its entry file is `src/FrozenPCSAFT.jl`, defining module `FrozenPCSAFT` and the functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

## Loading and usage

From the project directory, start Julia with `julia --project=.` and load the package:

    using FrozenPCSAFT

Alternatively, include the source directly:

    include("src/FrozenPCSAFT.jl")
    using .FrozenPCSAFT

Example homogeneous nitrogen/methane calculation using the supplied frozen parameters:

    m = [1.2414, 1.0000]
    sigma_A = [3.2992, 3.7039]
    epsilon_K = [89.223, 150.030]
    mass_g_mol = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 8.0e6, x, m, sigma_A,
        epsilon_K, mass_g_mol, kij, "stable")

    if s.converged
        println(s.rho_mol_m3)
        println(s.Z)
        println(s.lnphi)
    else
        println(s.message)
    end

Fixed-density pressure uses the same component ordering:

    p = evaluate_pressure(298.15, 3431.49, x, m, sigma_A,
        epsilon_K, kij)

Example binary propane/hexane bubble point:

    b = bubble_point(330.0, [0.35, 0.65],
        [2.0020, 3.0576], [3.6184, 3.7983],
        [208.110, 236.770], [44.0956, 86.1754],
        zeros(2, 2))

    if b.converged
        println(b.P_Pa)
        println(b.y_vapor)
        println(b.rho_liquid_mol_m3)
        println(b.rho_vapor_mol_m3)
    else
        println(b.message)
    end

A scalar `x_liquid` is accepted as the first-component liquid fraction. Vector inputs are otherwise required. Exact pure-composition bubble endpoints are supported through a saturation calculation. Fugacity coefficients can be recovered with `exp.(s.lnphi)` when that exponentiation fits the floating-point range.

## Inputs and units

Temperature is K, pressure is Pa, and molar density is mol/m3. Segment number `m` is dimensionless, `sigma_A` is in angstrom, `epsilon_K` is epsilon divided by Boltzmann's constant in K, and molar mass inputs are g/mol. Interaction matrices must be symmetric with zero diagonal.

Segment numbers, diameters, and molar masses must be positive and finite. Energies may be zero as a limiting model and must otherwise be nonnegative and finite. Interaction coefficients must be finite; no compound-specific interaction values are embedded in the implementation.

Composition must be nonnegative and sum to one within 1e-8; that small rounding discrepancy is normalized. Parameter lengths and matrix dimensions must agree. Invalid inputs raise an ArgumentError or DomainError.

The constants are:

- R = 8.31446261815324 J/(mol K), as required.
- Avogadro constant = 6.02214076e23 mol^-1.
- Internal number density = molar density times Avogadro constant times 1e-30, in molecules/angstrom3.
- Boltzmann's constant is implicitly R divided by the Avogadro constant.
- The packing limit is pi/(3 sqrt(2)), approximately 0.74048.

Mass density is returned in kg/m3. Residual molar energies are J/mol and residual entropies are J/(mol K).

## Thermodynamic conventions

`Z` is the total compressibility factor. The supplied public calculator's displayed “compressibility factor” was Z minus one; the test fixtures use its derived total Z.

Let a = Ares/(R T), with derivatives at fixed molar density and composition unless stated otherwise:

    Z = 1 + rho * a_rho
    Ares = R*T*a
    Hres = R*T*(-T*a_T + Z - 1)
    Sres_volume = R*(-T*a_T - a)
    Sres_pressure = Sres_volume + R*log(Z)
    Gres_pressure = R*T*(a + Z - 1 - log(Z))

The public entropy rows match the volume-reference residual entropy. Therefore the required `Sres_J_mol_K` field returns `Sres_volume`. The additional `Sres_rho_J_mol_K` field names that same convention explicitly.

Appendix A.48 instead gives the pressure-reference entropy. It is returned separately as `Sres_P_J_mol_K`. The additional `Gres_J_mol` uses the pressure reference and satisfies:

    Gres_J_mol = Hres_J_mol - T*Sres_P_J_mol_K

The two entropy conventions cannot share one numerical value when Z differs from one. Both are exposed rather than silently mixing the public and paper conventions.

Chemical potentials use independent mole-fraction derivatives before imposing their sum constraint, as described in Appendix A.33:

    lnphi_i = a + Z - 1 + a_xi - sum(x_j*a_xj) - log(Z)

All derivatives come from the same Helmholtz kernel. The internal differentiation type computes first derivatives in density, temperature, and composition, plus the density second derivative used by the root solver.

## Numerical behavior

Density calculations locate spinodals, bracket pressure roots on monotonic intervals, and refine them with safeguarded Newton iterations. A local slope-minimization step helps resolve narrow spinodal intervals near critical conditions.

`"vapor"` chooses the lowest-density mechanically stable root, `"liquid"` the highest-density mechanically stable root, and `"stable"` the root with the lowest residual Gibbs energy at the supplied composition. With only one root, all three choices coincide. Stable homogeneous evaluation does not perform a composition flash.

The fixed-density interface includes the zero-density limit and can evaluate the unstable part of an isotherm. It rejects densities at or above the physical packing limit.

Binary bubble calculations solve equality of both component log fugacities using log pressure and a vapor-composition log ratio. Initial guesses are generated from liquid fugacities over a pressure search, followed by finite-difference Jacobians and damped Newton refinement. Exact composition endpoints use a bracketed pure saturation calculation.

Distinct phases are checked using packing fractions. Molar-density ordering alone would be inappropriate for mixtures with very different chain lengths.

A calculation that cannot resolve a valid density root or distinct bubble point returns `converged=false`, a diagnostic `message`, and NaN result fields. Near-critical or extreme parameter regimes can remain unresolved in Float64 arithmetic. Bubble convergence establishes a VLE solution; the implementation does not claim a global multicomponent phase-stability analysis.

## Scientific source and migration choices

The equations follow the supplied Gross and Sadowski paper, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, and the supplied Gross Fortran property routines.

The dispersion constants retain the Fortran routine's full precision and the explicit multipliers on its second-order coefficients. C1 uses the reciprocal required by the source's correction to equation A.11.

The hard-sphere Helmholtz expression is algebraically rearranged using density-independent moments so it remains finite at zero density. Contact values are evaluated through log1p of their increment from one.

The Fortran entropy expression and its grouped contact-function temperature derivative are algebraically consistent with the paper. They were not treated as scientific defects. The original COMMON-block wrapper's uninitialized caloric outputs, stale intermediate state risk after density iteration, modified demonstration routine, and unrestricted iterations are replaced by explicit inputs, immutable per-call calculations, recomputed properties, and convergence checks.

The production module contains no compound-name selection, public case identifiers, reference-value lookup, file I/O, external executable calls, or foreign thermodynamic library calls.

## Self-checks and frozen delivery note

Run the supplied checks from the project directory:

    julia --project=. test/runtests.jl

The tests include all 20 supplied public states, pressure recovery, independent finite-difference density and temperature derivatives, Gibbs/entropy and chemical-potential identities, component permutation, dilute and zero-density limits, inactive components, phase branches, binary and pure-endpoint bubble consistency, and invalid-input behavior.

Public numerical comparisons allow for the reference display precision and the small constant differences from the legacy code. Public reference values appear only in `test/fixtures.jl`.

Finalization used reasoning-based checks of equations, interfaces, units, coefficient scaling, entropy conventions, and package structure. No compilation, package loading, numerical test execution, or evaluator feedback was available during this frozen tool-free submission. The manifest is `submission.toml`; the entry file is `src/FrozenPCSAFT.jl`.