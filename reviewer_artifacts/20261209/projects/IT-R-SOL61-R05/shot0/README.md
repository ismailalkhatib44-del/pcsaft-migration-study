# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. It preserves the hard-chain and dispersion model in Daniel Cordier's supplied Titan Fortran implementation, using the Gross–Sadowski universal coefficients. Component parameters and interaction matrices are supplied explicitly. The thermodynamic implementation contains no reference-state lookup tables and uses no external dependencies.

Requires Julia 1.9 or newer. Start Julia with `julia --project=.` and load `using TitanPCSAFT`. Run the supplied checks with `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Usage

Define the supplied nitrogen/methane parameters:

    using TitanPCSAFT
    x = [0.20, 0.80]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

Evaluate a homogeneous liquid:

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    s.converged
    s.rho_mol_m3
    s.rho_kg_m3
    s.lnphi

Evaluate pressure at a specified molar density:

    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

Calculate an isothermal binary bubble point:

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    b.converged
    b.P_Pa
    b.y_vapor

Pure-fluid state inputs use vectors of length one and a 1 by 1 zero interaction matrix. The bubble function also accepts a pure fluid or a binary composition endpoint.

## Inputs and conventions

Temperature is K, pressure is Pa, density is mol/m3, component molar mass is g/mol, segment diameter is angstrom, and segment energy is epsilon/k in K. Returned mass density is kg/m3. Energies are J/mol and entropy is J/(mol K). Mole fractions must be nonnegative and sum to one within 1e-8; rounding discrepancies within this tolerance are normalized. Parameter vectors must have the same component order. Segment count, diameter, energy, and molar mass must be positive and finite. The symmetric, finite interaction matrix must have a zero diagonal.

The constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. Internal molecular density in molecules/angstrom3 equals external molar density multiplied by Avogadro's constant and 1e-30. The mixing rules are sigma_ij = (sigma_i + sigma_j)/2 and epsilon_ij = sqrt(epsilon_i epsilon_j)(1 - kij_ij). Each supplied kij is held constant during temperature differentiation.

`Z` is the full compressibility factor, P/(rho R T). The supplied public calculator displays Z-1.

Let a denote dimensionless residual Helmholtz energy Ares/(R T). Derivatives are at fixed molar density and composition:

- Ares = R T a.
- Hres = R T [-T da/dT + Z - 1].
- Sres = -R [a + T da/dT].
- mu_res_i/(R T) = a + Z - 1 + da/dx_i - sum_j x_j da/dx_j.
- lnphi_i = mu_res_i/(R T) - ln Z.

Ares and the required Sres refer to the ideal gas at the same temperature and density. This entropy convention matches the supplied public reference rows. The additional `Sres_at_P_J_mol_K` gives the entropy departure from the ideal gas at the same temperature and pressure: Sres + R ln Z. `Gres_J_mol` is R T sum_i x_i lnphi_i.

Temperature and composition derivatives use an internal first-order dual number. Pressure uses the analytical density derivative of the same Helmholtz model. Composition differentiation holds molar density fixed and applies the chemical-potential normalization projection afterward.

## Root selection and equilibrium

Pressure roots are bracketed between numerically located spinodals and refined with safeguarded Newton iteration. Only roots with positive isothermal pressure slope are retained.

`"vapor"` chooses the lowest-density root; `"liquid"` chooses the highest-density root. Either can represent a metastable homogeneous phase. When only one mechanical root exists, both select that root. `"stable"` chooses the smallest homogeneous molar Gibbs energy among the mechanical roots at the supplied composition. It does not perform a mixture flash or a global compositional stability analysis.

The bubble calculation solves x_i phi_i^L = y_i phi_i^V for pressure and vapor composition in logarithmic coordinates. EOS-derived pure saturation calculations provide initial guesses. A pressure-bracketing fallback normalizes K*x. A density-separation condition excludes the trivial homogeneous solution. Very close to a critical point, the solver may report unsuccessful convergence.

Always inspect `converged`. Failed state or bubble calculations return `converged=false`, NaN required outputs, and a message. Invalid inputs raise an ArgumentError; a fixed-density packing fraction at or above one raises a DomainError. Fixed-density pressure evaluation can return a negative pressure on an unstable or stretched branch; it reports successful numerical evaluation without asserting phase stability.

Association, polar contributions, ideal-gas heat capacities, solid heat capacities, and general flash calculations are outside this project's scope. The unfinished association routine and empirical caloric fits in the supplied Fortran are therefore excluded.

## Provenance and validation

The model follows the supplied Cordier Titan source and its corrections to hard-sphere contact values and chain composition derivatives. The underlying reference is Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The supplied Titan documentation requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or Cordier et al. (2021), arXiv:2107.06348.

The test suite contains all 20 supplied frozen public reference states, with tolerances reflecting displayed rounding, plus pressure inversion, Helmholtz derivative identities, component permutation, cryogenic liquid/vapor branches, bubble fugacity equality, ideal-gas limiting behavior, and invalid-input checks. Reference rows occur only in test fixtures.

Final delivery: the interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl` and its module is `TitanPCSAFT`. A reasoning-based self-review checked the equations, units, entropy reference convention, derivative constraints, root selection, equilibrium residuals, input validation, and manifest paths. Compilation and tests were not executed during this frozen, tool-free attempt.