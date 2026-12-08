# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT model
of Gross and Sadowski, *Industrial & Engineering Chemistry Research*
40 (2001), 1244–1260, DOI 10.1021/ie0003887.

The evaluator manifest is `submission.toml`. It identifies
`src/PCSAFT.jl`, module `PCSAFT`, and the functions `evaluate_state`,
`evaluate_pressure`, and `bubble_point`.

Only Julia standard libraries are used. The model accepts explicit
parameters for one or two components. Association and polar contributions
are outside scope. The scientific core contains no compound database,
public case identifiers, or fitted corrections to the supplied references.

## Usage

Run Julia from the project root:

    julia --project=.

Load the entry file and evaluate a nitrogen/methane mixture:

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    s.converged
    s.rho_mol_m3
    s.lnphi

The homogeneous-state argument order is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Required returned fields are `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`.
Additional fields include calculated pressure, mass density,
pressure-referenced entropy, Gibbs energy, pressure slope, and diagnostics.
Fugacity coefficients can be obtained with `exp.(s.lnphi)` when
representable.

Fixed-density pressure does not need molar masses:

    p = evaluate_pressure(T, 3000.0, x, m, sigma, epsilon, kij)

It returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`.
Zero molar density gives the exact ideal-gas limit. Finite negative EOS
pressures at specified density are returned as mathematical evaluations;
this interface does not claim that such states are stable.

A binary bubble-point example is:

    b = bubble_point(330.0, [0.4, 0.6],
                     [2.0020, 3.0576],
                     [3.6184, 3.7983],
                     [208.110, 236.770],
                     [44.0956, 86.1754],
                     zeros(2, 2))

The argument order is:

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Returned fields include `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.
Pure-component endpoints use pure-fluid saturation. One-component inputs
also support saturation as a convenience.

## Units and input rules

Temperature is K, pressure Pa, molar density mol/m3, mass density kg/m3,
energy J/mol, and entropy J/(mol K). Segment number `m` is dimensionless.
`sigma_A` is in angstrom, `epsilon_K` is epsilon/k in K, and the explicitly
named molar-mass input is in g/mol.

Constants are:

- R = 8.31446261815324 J/(mol K).
- Avogadro's constant = 6.02214076e23 mol^-1.
- One angstrom = 1e-10 m.

Component vectors must have matching lengths of one or two. Molecular
parameters and molar masses must be finite and positive; `m` may be less
than one. Mole fractions must be finite, nonnegative, and sum to one
within 1e-8; accepted roundoff is normalized. Zero mole fractions are
supported. `kij` must be finite, symmetric, and have a zero diagonal,
with symmetry/diagonal tolerance 1e-12.

State temperature and pressure must be positive. Fixed-density input
must be nonnegative and must not exceed the close-packing fraction
pi/(3 sqrt(2)). Invalid inputs raise clear argument or domain errors.

## Thermodynamic conventions

`Z` is the full compressibility factor P/(rho R T). The supplied public
calculator's displayed compressibility field is Z-1.

`Ares_J_mol = R T ares` uses residual Helmholtz energy relative to an
ideal gas at the same temperature and density. Temperature derivatives
are taken at fixed density and composition.

The supplied public entropy rows follow the temperature-and-density
reference:

    Sres_J_mol_K = -R * (ares + T * dares_dT)

The pressure-referenced entropy from Appendix A is also returned:

    Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)

The remaining conventions are:

    Hres_J_mol = -R * T^2 * dares_dT + R * T * (Z - 1)
    Gres_J_mol = R * T * (ares + Z - 1 - log(Z))

Composition derivatives treat individual mole fractions as independent
before applying the chemical-potential projection. Differentiation of
the full hard-chain expression includes the explicit chain-weight
derivative missing from printed equation A.35. The dispersion derivative
is derived from the dispersion energy, resolving the superscript typo
in printed equation A.38.

## Numerical behavior

A shared Helmholtz core uses the paper's universal coefficients and
Lorentz–Berthelot rules, including the supplied symmetric interaction
matrix. Density-independent moment ratios and `log1p` remove apparent
zero-density singularities. Internal forward differentiation supplies
temperature, composition, and density derivatives. Pressure additionally
uses Appendix A's analytic expression.

Density searches use pressure stationary points, local refinement of
slope minima, and safeguarded Newton iterations. Mechanically unstable
roots are excluded. `"vapor"` selects the lowest-density admissible root,
`"liquid"` the highest, and `"stable"` the lowest Gibbs energy at the
specified composition. If there is only one root, all phase selections
return it. `"stable"` is homogeneous-root selection, not a global mixture
stability analysis or flash calculation.

Binary bubble calculations use damped Newton iterations with multiple
parameter-derived starting estimates. Acceptance checks pressure,
component fugacity equality, positive mechanical slopes, and agreement
with the liquid and vapor density branches. Trivial single-phase
solutions are rejected. Phase densities must differ by more than 1e-5
in relative terms, so sufficiently close critical states may be reported
as unresolved.

Numerical methods have finite iteration and search limits. Check
`converged` before using outputs. Failed calculations return
`converged=false`, NaN result fields, and diagnostic `message` text.
Unrepresentable calculations or unresolved phase equilibria are not
presented as valid results.

## Self-checks and verification status

Run the included self-tests:

    julia --project=. test/runtests.jl

Or use Julia's package test command:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover the 20 supplied public states with tolerances accommodating
display rounding and reference-calculator precision, pressure
reconstruction, analytic-pressure/Helmholtz-derivative agreement,
thermodynamic identities, dilute limits, invalid inputs, positive segment
numbers below one, component permutation, pure-component limits,
saturation, and binary bubble-point closure.

Final delivery note: `submission.toml` is the manifest and
`src/PCSAFT.jl` is the entry file. The equations, interfaces, units,
derivative conventions, and convergence acceptance rules received a
reasoning-based review. No compilation or numerical tests were executed
during the frozen tool-free attempt; included tests remain unexecuted.