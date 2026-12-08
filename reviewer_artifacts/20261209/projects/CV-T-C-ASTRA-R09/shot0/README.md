# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the Gross–Sadowski hard-chain and dispersion model using explicit parameters. No database, external package, network access, or Fortran installation is required.

Requires Julia 1.9 or later. Start Julia in this directory with `julia --project=.` and load `using TitanPCSAFT`. The evaluator can instead include `src/TitanPCSAFT.jl` directly; `submission.toml` declares the module and all three entry points.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the supplied example with `julia --project=. examples/titan.jl`.

## Inputs and outputs

The state interface is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Temperature is K, pressure Pa, segment diameter angstrom, segment energy epsilon/k in K, and input molar mass g/mol. The explicit molar-mass input follows the frozen contract; the returned mass density is kg/m³. Mole fractions must sum to one within 1e-10; only rounding-level deviations are normalized. Component parameters and masses must have matching lengths. Segment counts, diameters, and masses must be positive; energies may be zero but cannot be negative. Interaction matrices must be finite, symmetric, and have a zero diagonal.

State results include `rho_mol_m3`, `rho_mass_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Fugacities in Pa are `x .* exp.(lnphi) .* P_Pa`.

`"vapor"` selects the lowest mechanically stable density root and `"liquid"` the highest. `"stable"` selects the root with the smallest homogeneous Gibbs energy at the specified composition. When only one root exists, both explicit branch requests return it. This homogeneous selection does not replace a mixture flash or global composition-stability analysis.

The pressure interface is:

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

It returns pressure, total Z, residual molar Helmholtz energy, and convergence status. Zero density is supported exactly. A fixed-density state can have negative calculated pressure or be mechanically unstable; a successful evaluation does not assert phase stability.

The bubble interface is:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

It returns `P_Pa`, normalized `y_vapor`, both molar densities, and `converged`. Binary composition endpoints are supported. Successful results satisfy component fugacity equality and have distinct liquid and vapor densities. Failure returns `converged=false`, NaN thermodynamic outputs, and a message. Invalid inputs raise descriptive exceptions.

## Residual-property conventions

Let `a = Ares/(R*T)`, with `a_T` evaluated at fixed molar density and composition. Interaction parameters are held constant during differentiation.

- `Ares_J_mol = R*T*a`.
- `Hres_J_mol = R*T*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`, relative to the ideal gas at the same temperature and density.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`, relative to the ideal gas at the same temperature and pressure.
- `Gres_PT_J_mol = R*T*(a + Z - 1 - log(Z))`.

The supplied public entropy rows follow the fixed-density convention: they satisfy `Hres = Ares + T*Sres + R*T*(Z-1)`. Consequently that convention is used for the required entropy field. The additional fixed-pressure field implements Gross–Sadowski Appendix A.48 explicitly. The public reference's displayed “compressibility factor” is Z−1; this package always returns total Z.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`; `k_B = R/N_A`. One angstrom is 1e-10 m.

## Numerical and scientific implementation

The EOS follows Gross and Sadowski (2001), Table 1 and Appendix A, with Lorentz diameter mixing and `epsilon_ij/k = sqrt(epsilon_i*epsilon_j)*(1-kij)`.

The hard-sphere contact expression uses the squared denominator in Appendix A.7. C1 is the reciprocal compressibility expression, and C2 has the negative derivative sign. Chemical potentials are derived directly from the residual Helmholtz energy, retaining the direct chain-composition derivative missing from printed A.35. Temperature differentiation holds density fixed, correcting the legacy enthalpy routine's fixed-pressure differentiation.

Pressure uses an explicit analytic expression. Temperature and unconstrained composition derivatives use complex-step differentiation of the same Helmholtz implementation. Density-independent moment ratios and `log1p` provide a regular zero-density limit.

Density solutions partition the isotherm at detected spinodals and refine pressure brackets with safeguarded Newton iterations. The search is restricted to packing fractions below pi/(3*sqrt(2)). Bubble calculations combine vapor-composition iteration with pressure exploration and a safeguarded solve in log pressure. The base pressure search covers 1e-10 to 1e2 times the parameter-dependent scale R*T/B, where eta = B*rho_mol; additional points resolve the liquid spinodal interval. Coalescing phases with log density ratio at or below 1e-5 are not reported as resolved two-phase solutions.

Finite searches cannot guarantee finding every root for extreme parameters or every equilibrium in strongly nonideal mixtures. Bubble convergence establishes local liquid-vapor equality, not global multiphase stability. Association, explicit polar terms, solid properties, and empirical ideal-gas heat capacities are outside this implementation's scope.

## Validation and provenance

Run `julia --project=. test/runtests.jl`, or use `julia --project=. -e 'using Pkg; Pkg.test()'`.

The tests contain all 20 supplied public rows with tolerances allowing their displayed precision. Further tests check pressure from the Helmholtz density derivative, entropy from a temperature finite difference, chemical potentials from mole-number derivatives, component-order invariance, mass conversion, the zero-density limit, phase selection, invalid inputs, and binary bubble fugacity equality. Reference observations are confined to tests.

Scientific sources are Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied Titan Fortran implementation; and the supplied Cordier et al. (2021) alkanofer paper and parameter fixtures. The example retains the supplied N2–CH4 parameters and kij=0.03. No reference state is identified or special-cased by the EOS.

Final delivery: manifest `submission.toml`; entry file `src/TitanPCSAFT.jl`. Reasoning-based self-review covered equation signs, coefficient ordering, units, entropy references, derivative constraints, zero-density behavior, fugacity identities, root selection, and exclusion of trivial bubble solutions. Compilation and numerical tests were not executed because this delivery was tool-free; the included tests remain for the runner.