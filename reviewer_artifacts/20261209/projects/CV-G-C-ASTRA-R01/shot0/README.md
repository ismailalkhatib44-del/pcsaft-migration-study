# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT model for one or two components. It uses explicit parameters and Julia's standard-library LinearAlgebra module. There is no component database, external thermodynamic implementation, or runtime reference-table lookup.

Use Julia 1.9 or later:

    julia --project=. examples/basic.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

The interoperability manifest is `submission.toml`; the entry file is `src/GrossPCSAFT.jl`, defining module `GrossPCSAFT`.

## Interfaces

    using GrossPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

All results are named tuples. Check `converged` before using a bubble result; failure includes a message and NaN numerical fields. Homogeneous-state root failures raise an error. Invalid inputs raise ArgumentError, DimensionMismatch, or DomainError.

Temperatures are K, pressures Pa, molar densities mol/m3, and energies J/mol. Input `sigma_A` is in angstrom, `epsilon_K` means epsilon/k in K, and the contract's `molar_mass_g_mol` input is in g/mol. Mass density is returned in kg/m3. Input arrays are not mutated.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8; only roundoff within this tolerance is normalized. Parameters and molar masses must be positive. The interaction matrix must be finite, symmetric, and have zero diagonal. Fixed-density evaluation accepts zero density and rejects negative density or packing fractions at or above the supported close-packing boundary.

`phase="vapor"` selects the lowest-density mechanically stable root, `"liquid"` selects the highest, and `"stable"` selects the root with minimum molar Gibbs energy at the specified composition. If only one root exists, all three selections return it. This homogeneous root selection does not perform a mixture stability analysis or flash calculation.

State results include all required quantities, `lnphi`, mass density, packing fraction, residual internal and Gibbs energies, and the number of mechanically stable roots found.

## Entropy reference convention

The supplied public entropy values correspond to the ideal gas at the same temperature and density:

    Sres(T,rho)/R = -T * (d ares/dT at fixed rho,x) - ares

Accordingly, `Sres_J_mol_K` and `Sres_TV_J_mol_K` use this convention. This can be checked directly from the public rows using:

    T*Sres(T,rho) = Hres - R*T*(Z-1) - Ares

The paper's pressure-reference entropy, Eq. A.48, is also returned:

    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)

`Gres_J_mol` uses the pressure reference, so
`Gres = Hres - T*Sres_TP = R*T*sum(x .* lnphi)`.
`Z` is the total compressibility factor, not the public website's displayed `Z-1`.

## Scientific implementation

The Helmholtz kernel implements Appendix A's hard-sphere, chain, and first- and second-order dispersion contributions. It retains the supplied Fortran's full-precision universal coefficients and Lorentz–Berthelot combining rules. Association and explicit polar contributions are outside scope.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and k_B = R/N_A. Internally, molecular number density is in angstrom^-3; conversion from mol/m3 multiplies by N_A*1e-30.

Pressure uses the explicit density derivative of the Helmholtz expression. Temperature and unconstrained composition derivatives use complex-step differentiation of that same analytic kernel. Composition derivatives keep molecular density fixed and include the explicit chain-composition term. Moment ratios and log1p avoid zero-density singularities.

The reciprocal in Eq. A.11 is included, following the correction stated in the supplied Fortran. The implementation also avoids the legacy program's COMMON-block state, uninitialized caloric outputs, unchecked density iteration, and unreachable interactive driver.

Density calculations locate spinodals and refine bracketed roots with safeguarded Newton iteration. Positive local minima of the pressure derivative are further examined to resolve narrow near-critical unstable intervals.

Binary bubble calculations solve pressure equality and both component chemical-potential equalities with damped Newton iteration and multiple initial estimates. Accepted solutions are checked against the highest liquid and lowest vapor density roots and component fugacity equality. Pure endpoints use bracketed equality of phase Gibbs energies. This is a finite numerical search, not a guarantee of global convergence or phase stability. Unresolved critical states, including density separations below about 0.1%, are reported as unsuccessful.

## Verification status

No compilation or numerical tests were executed: the delivery envelope prohibited tools and runner feedback.

The reasoning-based review checked units, coefficient indexing, the reciprocal correction, regular zero-density expressions, fixed-density temperature derivatives, unconstrained composition derivatives, phase-root selection, and the public entropy convention.

The included runnable tests cover all 20 supplied public states, pressure reconstruction, independent finite-difference Helmholtz identities, Gibbs/fugacity consistency, component permutation, pure endpoints, the ideal-gas limit, density branches, binary bubble equilibrium, and invalid inputs. Reference numbers occur only in tests and never influence the EOS implementation.

Scientific provenance: Joachim Gross and Gabriele Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260; supplied Appendix A page images and PC_SAFT_PROP.f.