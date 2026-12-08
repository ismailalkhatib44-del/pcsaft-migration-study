# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation for one or two components. Only Julia standard libraries are used. Component names and reference-case identifiers are absent from the implementation.

The discovery manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Use Julia 1.9 or later from the project directory:

    julia --project=. examples/basic.jl

Load with `using PCSAFT`, or include `src/PCSAFT.jl` and use `.PCSAFT`.

Required calls:

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase)
    evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij)

Inputs are vectors in a common component order. Mole fractions must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized. Parameters and molar masses must be positive. The interaction matrix must be finite, symmetric, and have zero diagonal. Fractional segment counts below one are supported.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameter is explicitly in angstrom, energy parameter is epsilon/k in K, and input molar mass is in g/mol.

`evaluate_state` returns density, full `Z`, residual Helmholtz energy, enthalpy, entropy, `lnphi`, and `converged`. Obtain fugacity coefficients with `exp.(result.lnphi)`. Additional outputs include mass density, packing fraction, pressure residual, all detected mechanically stable density roots, and residual Gibbs energy.

`evaluate_pressure` accepts zero density and returns its analytic ideal-gas limit. A finite negative EOS pressure can occur at a prescribed density; the returned mechanical-stability flag and pressure make this explicit.

## Entropy convention

The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly:

- `Sres_J_mol_K = -R * (a + T * da/dT)`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R * log(Z)`.

Here `a = Ares/(RT)`, and the temperature derivative holds molar density and composition fixed. The second field is the same-temperature, same-pressure convention in paper equations A.47–A.48.

This distinction is observable in the supplied reference table. For example, its first row gives approximately -0.1768 J/(mol K) at fixed density; including `R*log(Z)` changes that value. Residual enthalpy uses equation A.46, and `Gres_TP_J_mol` satisfies both `Hres - T*Sres_TP` and `RT*sum(x .* lnphi)`.

## Numerical methods

A single residual Helmholtz expression supplies pressure, fugacity, and caloric properties. An internal scalar differential number evaluates first and second derivatives by the chain rule. Temperature derivatives include the temperature-dependent segment diameters. Composition derivatives are unconstrained before the chemical-potential projection in equation A.33.

The hard-sphere expression is rearranged to remove zero-density divisions. Contact values use `log1p`, and dispersion polynomials use Horner evaluation.

Density solving partitions the admissible packing-fraction interval at detected pressure extrema and uses safeguarded Newton iteration on increasing branches:

- `"vapor"` selects the lowest mechanically stable density root.
- `"liquid"` selects the highest.
- `"stable"` selects the lowest homogeneous Gibbs energy among these roots.

A single root is returned for either phase label when only one exists. `"stable"` does not perform a composition stability analysis or a multiphase flash.

The binary bubble solver simultaneously enforces pressure equality and component chemical-potential equality, with positive densities and normalized vapor composition. It uses logarithmic density variables, vapor composition log odds, damped Newton steps, line searches, and parameter-derived multiple starting guesses. Pure endpoints are solved with two density unknowns. Identical-phase solutions are discouraged by residual deflation and rejected by a density-separation check.

Invalid inputs raise `ArgumentError`. Failed homogeneous calculations raise `ConvergenceError`; an unsuccessful bubble search returns `converged=false` and NaN outputs. Iterations are bounded. Very near critical points, extremely small phase separation, or unresolved narrow branches can prevent convergence. Bubble convergence establishes distinct mechanically stable coexistence, not a global phase-stability proof.

## Scientific basis and migration decisions

The implementation follows the supplied Gross and Sadowski paper, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, particularly Appendix A, and the full-precision coefficients in the supplied `PC_SAFT_PROP.f`.

The implementation retains the original Lorentz–Berthelot mixing rules and both dispersion contributions. It includes the reciprocal correction to equation A.11. Differentiating the full chain expression also retains the explicit composition derivative of the chain-weight factor, which is present in the Fortran implementation but omitted from printed equation A.35.

Constants are:

- `R = 8.31446261815324 J/(mol K)`.
- `NA = 6.02214076e23 mol^-1`.
- Boltzmann's constant is implicitly `R/NA`.
- One cubic angstrom is `1e-30 m3`.
- The packing-fraction domain ends at `pi/(3*sqrt(2))`.

The migration replaces common-block state and fixed component limits with local data. Caloric outputs are computed directly and returned explicitly. It avoids the supplied driver's unreachable equilibrium loop, inconsistent argument declarations, uninitialized caloric transfers, and stale density-dependent intermediate values.

Association, explicit polar terms, temperature-dependent interaction parameters, solid phases, and general flash/LLE calculations are outside this implementation.

## Verification status

No tools, compilation, or execution were used during this frozen delivery. Reasoning-based self-review covered coefficient indexing and scaling, derivative propagation, density units, composition derivatives, the corrected reciprocal, entropy references, phase selection, convergence criteria, and interface signatures.

Included executable checks cover all 20 public density/caloric rows, six fugacity references, nine bubble references, independent finite-difference derivatives, permutation invariance, dilute limits, phase branches, and invalid inputs. They have not been executed in this attempt.

Run them with:

    julia --project=. -e "using Pkg; Pkg.test()"