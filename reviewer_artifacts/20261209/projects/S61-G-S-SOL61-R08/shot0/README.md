# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. Runtime code uses Base Julia only. Component parameters and binary interaction parameters are always explicit.

Load with `julia --project=.` followed by `using GrossPCSAFT`, or include `src/GrossPCSAFT.jl` and use `.GrossPCSAFT`.

Example:

    using GrossPCSAFT
    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    masses = [16.0425, 44.0956]
    kij = zeros(2, 2)
    s = evaluate_state(423.15, 8e6, [0.5, 0.5],
                       m, sigma, epsilon, masses, kij, "stable")
    println(s.rho_mol_m3, " ", s.Z)
    println(exp.(s.lnphi))
    p = evaluate_pressure(423.15, s.rho_mol_m3, [0.5, 0.5],
                          m, sigma, epsilon, kij)
    println(p.P_Pa)

For a binary bubble point:

    b = bubble_point(300.0, [0.5, 0.5],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2, 2))
    if b.converged
        println(b.P_Pa, " ", b.y_vapor)
    else
        println(b.message)
    end

## Units and conventions

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, molar energies J/mol, and entropy J/(mol K). The explicitly named parameter inputs `sigma_A` and `molar_mass_g_mol` use Å and g/mol. `epsilon_K` is epsilon/k in K; `m` and `kij` are dimensionless. Constants are R = 8.31446261815324 J/(mol K), Avogadro's number = 6.02214076e23 mol⁻¹, and k = R/NA. Internal molecular number density is Å⁻³.

Compositions must be nonnegative and sum to one within 2e-8; rounding discrepancies are normalized. Interaction matrices must be finite, symmetric, and have a zero diagonal. Positive m values below one are permitted, as in the supplied argon parameters. Zero dispersion energy is also permitted.

`Z` is the full compressibility factor, including the ideal-gas contribution. `Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same temperature and density. `Hres_J_mol` is residual enthalpy.

The supplied public entropy rows satisfy the same-density convention:
`Sres = (Ures - Ares)/T`.
Accordingly, the required `Sres_J_mol_K` field and `Sres_TV_J_mol_K` use that convention. The separate `Sres_PT_J_mol_K` field implements Appendix A.48 and the Fortran same-pressure convention:
`Sres_PT = Sres_TV + R*log(Z)`.
`Gres_PT_J_mol = Hres - T*Sres_PT`. Fugacity coefficients use this same-pressure Gibbs convention, with natural logarithms returned in `lnphi`.

## Numerical behavior

Density solutions are bracketed over the physical packing range, with refined pressure extrema inserted into the root search. `"vapor"` selects the lowest mechanically stable density root, `"liquid"` the highest, and `"stable"` the root with minimum Gibbs energy at the supplied composition. A single available root is returned for any phase request.

The stable homogeneous-state selection compares density roots at fixed composition; it is not a mixture flash or a test of stability against changes in composition. Requested vapor and liquid branches can be metastable.

Caloric and composition derivatives use an internal forward differential implementation applied to one residual Helmholtz expression. Pressure and its density slope use the corresponding analytic equations. No finite differences are used for reported thermodynamic properties. Bubble iteration uses finite differences only for its nonlinear-solver Jacobian.

Bubble points satisfy both component fugacity equalities and require distinct liquid and vapor densities. Pure-composition endpoints use pure saturation. Newton iteration is supplemented by composition iteration and pressure bracketing. Near critical points, at extremely low saturation pressures, or for unusual parameter sets, a solve may fail; failure returns `converged=false` with NaN bubble outputs. Homogeneous-state root failure raises a clear error. Root discovery uses a finite grid and cannot guarantee detection of arbitrarily narrow additional branches.

Fixed-density pressure evaluation supports zero density and reports negative-pressure or mechanically unstable portions of an isotherm without treating them as equilibrium states. Its `converged` field describes finite evaluation, and `mechanically_stable` reports the pressure-slope sign.

## Scientific migration

The equations implement Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, especially Appendix A and Table 1, using the supplied Fortran coefficients at full precision. The reciprocal correction to C1 in A.11 is included. Lorentz–Berthelot combining rules and the supplied one-fluid dispersion mixing rules are retained.

The implementation replaces COMMON blocks, fixed-size work arrays, stale intermediate values, and unrestricted Newton density updates. Composition differentiation includes the explicit derivative of the chain prefactor as well as the contact-function derivative. Thermodynamic outputs are calculated directly instead of copying uninitialized caloric variables from the original wrapper.

## Validation and finalization note

Manifest: `submission.toml`. Entry file: `src/GrossPCSAFT.jl`.

Run the supplied checks with `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover the 20 frozen public states, pressure reconstruction, Helmholtz derivative identities, entropy-reference conversion, component permutation, ideal-gas limits, invalid inputs, and binary bubble fugacity equality.

Reasoning-based self-review checked coefficient scaling, density-unit conversion, C1 derivatives, the dilute limit, unconstrained composition derivatives, phase-root selection, entropy conventions, and the required manifest interfaces. Compilation and tests were not executed: the delivery envelope forbids tools and provides no runtime feedback.