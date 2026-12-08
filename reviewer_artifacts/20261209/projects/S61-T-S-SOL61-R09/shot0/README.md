# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT, modernized from Daniel Cordier's supplied Titan Fortran implementation and checked by reasoning against Gross and Sadowski (2001), especially Table 1 and Appendix A.

Julia 1.9 or later is required. The only runtime dependency is the standard library `LinearAlgebra`. No parameter database, network access, external executable, or thermodynamic package is required.

## Use

From the project directory:

    julia --project=. examples/demo.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

An explicit binary calculation:

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       masses, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

For a pure fluid use length-one vectors and a 1×1 zero interaction matrix. Inputs are copied; calls have no persistent mutable state.

## Interfaces and units

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, masses_g_mol, kij, phase)` returns molar and mass densities, full compressibility factor `Z`, residual molar Helmholtz energy, enthalpy, entropy, natural logarithms of fugacity coefficients, reduced residual chemical potentials, packing fraction, calculated pressure, and `converged`.
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns pressure, full `Z`, residual molar Helmholtz energy, and `converged`.
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, masses_g_mol, kij)` requires two components and returns bubble pressure, normalized vapor composition, both molar densities, both phase log fugacity coefficients, and `converged`. Exact endpoint compositions invoke pure saturation.

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³, energies J/mol, and entropy J/(mol K). Component molar masses are input in g/mol and segment diameters in angstrom. Segment energy is epsilon/k in K. Mole fractions must be finite, nonnegative, and sum to one within 1e-10; only roundoff within that tolerance is normalized. Segment numbers, diameters, energies, and masses must be strictly positive.

`kij` is a finite symmetric matrix with zero diagonal. Symmetry and diagonal discrepancies no larger than 1e-12 are treated as roundoff. Its entries are fixed during temperature differentiation. Arbitrary component parameters are used directly; there is no component-name dispatch.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `1 Å³ = 1e-30 m³`. The corresponding Boltzmann constant is R/N_A.

## Scientific conventions

The model contains hard-chain and dispersion contributions only. Association, explicit polar terms, solids, ideal-gas heat-capacity correlations, and transport models are outside scope.

The reduced residual Helmholtz energy is a = Ares/(RT). Properties obey:

    Z = 1 + rho * (partial a / partial rho) at fixed T,x
    Hres/(RT) = -T * (partial a / partial T) at fixed rho,x + Z - 1
    Sres/R = -T * (partial a / partial T) at fixed rho,x - a + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)
    lnphi_i = mu_res_i/(RT) - log(Z)

Ares is relative to an ideal gas at the same temperature and density. Hres and Sres use the same-temperature, same-pressure ideal-gas convention of Appendix A. `Z` includes the ideal contribution of one; the supplied EgiChem displayed field is Z−1.

Composition derivatives hold total number density fixed and temporarily treat mole fractions as independent. This preserves the chemical-potential subtraction in equation A.33 and includes the direct chain contribution omitted in the printed A.35. The contact correlation uses the squared denominator in A.7. Cross energies use sqrt(epsilon_i epsilon_j)*(1−kij).

Pressure uses explicit Appendix A density derivatives. Temperature and composition derivatives use complex-step differentiation of the same Helmholtz expression. Stable low-density algebra and `log1p` avoid the original zero-density singularities.

## Solvers and failure behavior

Density solving locates spinodals, brackets pressure roots on monotonic branches, and retains mechanically stable roots below eta = pi/(3 sqrt(2)). A logarithmic grid covers dilute densities; refinement of local pressure-slope minima improves resolution near critical conditions.

`"vapor"` selects the lowest stable density root and `"liquid"` the highest. When only one exists, either returns it. `"stable"` minimizes molar Gibbs energy among homogeneous roots at the supplied composition. This is homogeneous root selection, not a multicomponent flash or a global composition-stability analysis.

Binary coexistence solves pressure and chemical-potential equality with bounded density/composition transformations and damped Newton iterations. Multiple parameter-based starting guesses are attempted. Accepted results must have positive pressure, distinct densities, positive pressure slopes, the requested vapor/liquid root ordering, and matching component fugacities. Pure saturation uses bracketed Gibbs-energy equality.

Invalid inputs and failed root searches raise descriptive Julia exceptions. A homogeneous solution whose pressure closure fails is returned with `converged=false`. Bubble searches that fail or find only a trivial single-phase solution raise an error. Finite numerical searches can fail close to critical points or for extreme parameters; failure is never reported as successful coexistence.

Fixed-density evaluation supports rho=0 exactly. Negative calculated pressure on a homogeneous equation-of-state branch is returned without attempting fugacity logarithms.

## Validation and reference discrepancy

The supplied public entropy column is inconsistent with its Ares, Hres, and Z columns under Appendix A's definitions. For example, PUB-03 implies Sres approximately −0.3934 J/(mol K) from A.49–A.50, whereas its listed entropy is −0.2367. This implementation preserves the paper's thermodynamic identities. Tests compare density, Z, Ares, and Hres to all twenty public rows and reconstruct a consistent entropy from those rounded columns.

Included self-tests cover input rejection, the zero-density and dilute-gas limits, pressure round trips, independent finite-difference density and temperature derivatives, the Gibbs identity, weighted chemical potentials, component permutation, distinct cryogenic density branches, binary fugacity equality, and endpoint saturation.

The frozen tool-free attempt allowed reasoning-based review only. No Julia compilation, examples, or tests were executed before submission. Review checked coefficient ordering, SI conversions, contact-correlation powers, fixed-density differentiation, direct composition terms, entropy conventions, root selection, and rejection of trivial bubble solutions.

Scientific attribution: Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; supplied Titan implementation by Daniel Cordier (2013–2021), with the parameter slice and context described in Cordier et al. (2021). The Fortran console-output library was not incorporated.