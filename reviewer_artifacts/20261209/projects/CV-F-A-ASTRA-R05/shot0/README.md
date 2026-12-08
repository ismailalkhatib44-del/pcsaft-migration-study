# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries.

The interoperability manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and load the package:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, [0.5, 0.5],
                           m, sigma, epsilon, mw, kij, "stable")

    pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                                 [0.5, 0.5], m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.2, 0.8],
                          m, sigma, epsilon, mw, kij)

Always inspect `converged`. Invalid inputs raise an error. Unresolved state or bubble searches return `converged=false`, NaN outputs, and an explanatory message.

Run the included tests with:

    julia --project=. test/runtests.jl

## Inputs and outputs

Temperature is K, pressure Pa, molar density mol/m3, energy J/mol, and entropy J/(mol K). Segment diameter `sigma_A` is angstrom; `epsilon_K` is epsilon/k in K. The contract specifies molar mass input in g/mol; mass density output is kg/m3.

Composition must contain finite nonnegative fractions summing to one within 1e-8. Small normalization roundoff is removed. Parameter vectors share component order. Segment count, diameter, energy parameter and molar mass must be finite and positive. Segment counts below one are supported. The finite interaction matrix must be symmetric with zero diagonal.

`evaluate_pressure` also accepts zero density and returns its exact ideal-gas limit. It evaluates a homogeneous EOS even when pressure is negative or the state is mechanically unstable; `mechanically_stable` and `dP_drho` identify this behavior.

`evaluate_state` returns all required fields, both `phi` and `lnphi`, mass density, and diagnostics. `"vapor"` selects the lowest mechanically stable density root, `"liquid"` the highest, and `"stable"` the root with minimum molar Gibbs energy. If only one such root exists, all three choices select it. This root comparison does not perform a global mixture phase-stability analysis.

`bubble_point` requires two component parameter sets and a specified liquid composition. Pure-composition endpoints are supported. It returns pressure, normalized vapor composition, distinct phase densities, convergence status, and equilibrium residuals.

## Entropy convention

`Ares_J_mol` is the residual Helmholtz energy relative to the ideal gas at the same temperature and density.

The supplied public entropy numbers use the same-temperature-and-density residual convention. Accordingly:

- `Sres_J_mol_K = -R (a + T da/dT)` at fixed density and composition.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)` gives the same-temperature-and-pressure residual entropy of Appendix A.48.
- `Hres_J_mol = RT (-T da/dT + Z - 1)`.
- `Gres_J_mol = Hres_J_mol - T Sres_TP_J_mol_K`.

Here `a = Ares/(RT)`. This explicitly distinguishes the two entropy references.

## Scientific implementation

The source implements Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887: Table 1, Appendix A.3–A.19, and thermodynamic derivatives of residual Helmholtz energy. Lorentz–Berthelot mixing uses the supplied, temperature-independent `kij`. Association and polar contributions are excluded.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol^-1. Thus the corresponding Boltzmann constant is R/N_A. Internal number density is molecules/angstrom^3.

An internal forward differentiation type supplies first and second derivatives. Pressure, caloric properties, and chemical potentials all derive from the same Helmholtz expression. Composition derivatives hold other mole fractions fixed before applying the chemical-potential projection. This retains the explicit derivative of the chain prefactor, which is absent from the printed A.35 expression.

Density searches locate spinodals and bracket roots on increasing pressure intervals. Bubble calculations solve pressure and component chemical-potential equalities simultaneously, using damped Newton iterations, multiple parameter-based starts, and independent density-branch checks.

Packing fraction is restricted to 0–0.74048. Finite numerical searches may fail near critical degeneracy, at extremely dilute saturation conditions, or for difficult parameter sets. A failed search is not proof that equilibrium does not exist. Bubble convergence establishes the stated two-phase equations and mechanical branch conditions; it is not a global Gibbs-energy minimization over all possible phase splits.

## Review and tests

The included tests cover all 20 public homogeneous states, six public fugacity cases, nine public bubble points, pressure/Helmholtz and entropy derivatives, Gibbs identities, component permutation, the zero-density limit, and invalid inputs.

Reasoning-based self-review checked equation transcription, unit conversion, entropy references, unconstrained composition derivatives, branch selection, and rejection of trivial equal-density bubble solutions.

No compilation or tests were executed during this tool-free submission. The tests are supplied for the runner; no runtime validation is claimed.