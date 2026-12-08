# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation for one- and two-component systems. Production code
uses no external packages or executable programs. Component parameters are
always explicit.

## Usage

From the project directory, start `julia --project=.` and use:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    s = evaluate_state(423.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    s.converged || error(s.message)

    q = evaluate_pressure(423.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)

    b = bubble_point(250.0, x, m, sigma, epsilon, mass, kij)
    if b.converged
        println((b.P_Pa, b.y_vapor))
    end

Alternatively, load `src/PCSAFT.jl` with `include` and use `.PCSAFT`.

Inputs use K, Pa, mol/m³, and g/mol for the explicitly named molar-mass
argument. `sigma_A` is in angstrom and `epsilon_K` means epsilon/k in K.
Outputs use mol/m³, kg/m³, J/mol, and J/(mol K). Compositions must be
nonnegative and sum to one within `1e-8`; small rounding errors are
normalized. `m`, diameter, energy, and molar mass must be finite and positive.
Values of `m` below one are supported. `kij` must be finite, symmetric, and
have a zero diagonal.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol⁻¹`, and `k_B = R/N_A`.
One angstrom equals `1e-10 m`.

## Thermodynamic conventions

The Helmholtz implementation follows Appendix A, equations A.3–A.19.
Lorentz–Berthelot mixing uses
`sigma_ij = (sigma_i + sigma_j)/2` and
`epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k) * (1-kij)`.

For `a = Ares/(RT)`, derivatives hold molar density and composition fixed
unless stated otherwise:

- `Z = 1 + rho * da/drho`.
- `Ares_J_mol = RT*a`.
- `Hres_J_mol = RT*(-T*da/dT + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*da/dT)`.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = RT*(a + Z - 1 - log(Z))`.

The required entropy field uses the ideal gas at the same temperature and
density, matching the supplied public reference values. The additional
`Sres_PT_J_mol_K` field uses the ideal gas at the same temperature and
pressure, as in paper equation A.48. `Z` is the full compressibility factor;
the public display described as compressibility factor reports `Z-1`.

Fugacity coefficients are returned as `lnphi`. Composition derivatives are
unconstrained partial derivatives of the Helmholtz expression, followed by
the chemical-potential correction in A.33.

## Numerical behavior

Temperature, composition, and density derivatives use internal forward
automatic differentiation. Second density derivatives provide mechanical
stability checks. The hard-sphere Helmholtz expression is rewritten in
moment ratios to preserve its zero-density limit.

Density calculations locate pressure extrema, bracket roots on increasing
pressure intervals, and refine them with safeguarded Newton iterations.
`"vapor"` selects the lowest mechanically stable density; `"liquid"` selects
the highest. `"stable"` selects the smallest molar Gibbs energy among these
homogeneous roots at the specified composition. This selection does not
perform a mixture flash or a global composition-stability analysis.

The density domain ends just below the paper's closest-packing limit
`pi/(3*sqrt(2))`. Fixed-density evaluation also permits zero density and
negative calculated pressures, since it evaluates an imposed homogeneous
EOS state.

Binary bubble calculations use parameterized pure saturation seeds,
damped fugacity iteration, and safeguarded Newton refinement. Both
component fugacity equalities and distinct phase densities must pass before
convergence is reported. Pure-composition endpoints use pure-fluid
coexistence. Absent or numerically unresolved coexistence, including
degenerate critical solutions, returns `converged=false`.

Invalid inputs raise clear exceptions. Unsuccessful iterative calculations
return `converged=false`, a message, and NaN result fields.

## Submission and checks

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, module `PCSAFT`.

`test/runtests.jl` includes the twenty supplied public states, input rejection,
the zero-density and Carnahan–Starling limits, pressure inversion,
component permutation, caloric and Gibbs identities, binary fugacity
equilibrium, and a pure-composition bubble endpoint. Run with
`julia --project=. -e 'using Pkg; Pkg.test()'`.

Reasoning-based self-review checked coefficient transcription, angstrom
conversion, full-Z convention, entropy reference, unconstrained composition
derivatives, mechanical root selection, and rejection of homogeneous
solutions by the bubble solver. No compilation or tests were executed in
the frozen tool-free attempt.