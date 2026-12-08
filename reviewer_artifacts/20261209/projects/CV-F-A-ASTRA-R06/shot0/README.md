# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for one or two components. Only Julia standard
libraries are required.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

Run Julia from this directory with `julia --project=.` and load the package
with `using PCSAFT`. Direct inclusion also works:
`include("src/PCSAFT.jl"); using .PCSAFT`.

Example homogeneous calculation:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon,
                       masses, kij, "stable")
    s.converged
    s.rho_mol_m3
    exp.(s.lnphi)

Fixed-density pressure and binary bubble point:

    p = evaluate_pressure(298.15, 822.0, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    b.converged
    b.P_Pa
    b.y_vapor

Inputs use K, Pa, and mol/m³. Segment diameters are explicitly in angstrom,
energy parameters are epsilon/k in K, and input molar masses are in g/mol.
Outputs use SI, including J/mol and J/(mol K). Composition vectors must
be nonnegative and sum to one within 1e-8; accepted roundoff is normalized.
Interaction matrices must be finite, symmetric, and have zero diagonal.
All segment counts, diameters, energy parameters, and molar masses must
be positive. Fractional segment counts below one are supported.

`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Internal molecular densities use Å⁻³, with
`rho_number = rho_molar * N_A * 1e-30`.

Thermodynamic conventions:

- `Z` is the total compressibility factor, including the ideal contribution.
- `Ares_J_mol` is RT times the reduced residual Helmholtz energy.
- `Hres_J_mol` is RT times `(Z - 1 - T*dares_dT)` at fixed density.
- `Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
  same temperature and density: `R*(-ares - T*dares_dT)`. This matches the
  supplied public caloric table.
- `Sres_TP_J_mol_K` additionally includes `R*log(Z)`, giving the residual
  entropy at equal temperature and pressure.
- `lnphi` follows Appendix A.32–A.33. `Gres_J_mol` equals both
  `RT*sum(x .* lnphi)` and `Hres - T*Sres_TP`.

The implementation follows Table 1 and Appendix A of Gross and Sadowski,
Industrial & Engineering Chemistry Research 40 (2001), 1244–1260,
DOI 10.1021/ie0003887, as supplied in the packet. Temperature and composition
derivatives are propagated by an internal forward-mode differentiator.
Differentiating the full Helmholtz expression retains the explicit
composition derivative of the chain logarithm. Pressure is evaluated
independently using the analytic density-derivative equations.

Density roots are bracketed across the admissible packing interval,
augmented with spinodal locations. Mechanically unstable roots are removed.
`"vapor"` selects the lowest remaining density, `"liquid"` the highest,
and `"stable"` the lowest homogeneous Gibbs energy at the specified
composition. This last option is not a multicomponent stability analysis
or a phase-split calculation.

Bubble calculations solve equal pressure and component chemical potentials
with damped Newton iterations and deterministic multiple initial guesses.
They require distinct, mechanically stable phase densities and verify the
outer density branches before declaring convergence. Exact binary pure
endpoints use a two-variable saturation solve. Near-critical, extreme,
or non-VLE inputs can fail; failure returns `converged=false` and NaN
thermodynamic results. Invalid inputs raise clear errors. A finite search
cannot guarantee discovery of every root or coexistence solution for every
possible parameter set. Association, explicit polarity, and global
liquid-liquid or multiphase stability analysis are outside scope.

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied caloric/density rows, six fugacity rows,
nine bubble points, equilibrium residuals, independent finite-difference
derivatives, Gibbs identities, permutation invariance, pure endpoints,
zero density, and invalid inputs. Reference values occur only in tests;
the implementation uses explicit parameters.

Reasoning-based self-review was completed for coefficient transcription,
unit conversions, chain and dispersion derivatives, entropy reference
states, chemical potentials, branch selection, and rejection of trivial
bubble solutions. Compilation and numerical tests were not executed:
this submission was prepared under the frozen tool-free delivery envelope.