# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It implements the Gross–Sadowski hard-chain and dispersion equations represented in Daniel Cordier's supplied Titan Fortran implementation. Parameters are explicit; the library contains no component database, reference-state lookup, or external dependencies.

Load from the project directory:

    julia --project=. -e 'using TitanPCSAFT'

Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

Example:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Always inspect `converged` before using numerical results. Failed state or bubble calculations return `converged=false`, a reason, and NaN required numerical outputs. Invalid inputs raise clear argument or domain errors.

## Units and conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter is explicitly supplied in angstrom, and the interface's molar-mass argument is explicitly supplied in g/mol. Returned mass density converts molar mass to kg/mol.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `1 angstrom = 1e-10 m`.

Required vectors share component order. Mole fractions must be finite, nonnegative, and sum to one within 1e-8; accepted rounding error is normalized. Segment counts and diameters must be positive; segment energies may be zero or positive. Molar masses must be positive. Interaction matrices must be finite, symmetric, and have zero diagonals, with a 1e-12 rounding tolerance. Supplied `kij` values remain constant with temperature.

The mixing rules are arithmetic segment diameter and geometric segment energy multiplied by `(1-kij)`. Association and polar contributions are outside scope.

Let `a = Ares/(RT)` and let its temperature derivative be taken at fixed molar density and composition:

- `Ares = RT a`, relative to ideal gas at the same temperature and density.
- `Ures = -RT² ∂a/∂T`.
- `Hres = Ures + RT(Z-1)`.
- `Sres = Ures/T - R a`, relative to ideal gas at the same temperature and density.
- `lnphi_i = mu_res_i/(RT) - ln(Z)`.

The supplied public entropy rows follow this density reference convention. An additional `Sres_TP_J_mol_K` field supplies the same-pressure convention, `Sres + R ln(Z)`. Returned `Z` is the compressibility factor itself; the supplied public page displayed `Z-1`.

## Numerical behavior

Pressure uses analytic density derivatives of the residual Helmholtz equations. Temperature and composition derivatives use complex-step differentiation of the same Helmholtz function, including temperature-dependent effective diameters. This corrects the source's enthalpy differentiation convention by holding density fixed.

Density calculations locate spinodals and bracket roots on mechanically stable intervals. Vapor selects the smallest stable density; liquid selects the largest. Stable selects the lowest homogeneous Gibbs energy at the supplied composition. This selection does not perform a general mixture flash or global composition-stability analysis.

Bubble calculations solve equality of both component fugacities in logarithmic pressure and vapor composition, with damped Newton iterations. Initial estimates come from parameterized pure saturation and liquid fugacities. Exact pure composition endpoints use pure saturation. Coincident single-phase solutions are rejected. At or extremely near a critical point, or outside a two-phase region, a distinct bubble solution may not converge.

Density root enumeration extends to packing fraction `1-1e-7`. Fixed-density evaluation accepts packing fractions below one and supports the exact zero-density limit.

## Checks and delivery

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Run the recreated Titan example with:

    julia --project=. examples/titan_binary.jl

The tests cover all 20 frozen public rows, pressure inversion, thermodynamic identities, dilute and vacuum limits, component permutation, invalid inputs, and binary fugacity equality.

This delivery was reviewed by reasoning only: SI density conversion, the zero-density limit, coefficient transcription, density and composition derivatives, entropy reference conventions, Gibbs root selection, and rejection of trivial bubble solutions were checked. Compilation and tests were not executed because the delivery envelope forbids tools.

The evaluator manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, module `TitanPCSAFT`.