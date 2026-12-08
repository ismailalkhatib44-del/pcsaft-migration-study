# GrossPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
2001 PC-SAFT model for one or two components. Only the Julia standard
libraries are used. All component parameters and binary interactions are
explicit inputs.

Requires Julia 1.9 or later. From the project directory:

    julia --project=. examples/usage.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

The evaluator can also load the module directly:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

## Interfaces

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Returns `rho_mol_m3`, `rho_mass_kg_m3`, total `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields
include `Sres_TP_J_mol_K`, `Gres_J_mol`, packing fraction `eta`, and
`P_calculated_Pa`. Fugacity coefficients are `exp.(state.lnphi)`.

`phase` is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest
mechanically stable density root; liquid selects the highest. Stable
selects the root with the lowest residual molar Gibbs energy at the
supplied composition. This comparison concerns density roots at fixed
composition; full mixture stability analysis is outside this interface.

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`, with additional
pressure derivative and mechanical-stability fields. Zero density returns
the ideal dilute limit. A finite evaluation can describe an unstable
homogeneous density; inspect `mechanically_stable` when appropriate.

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Requires two components and returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Endpoint liquid
compositions use pure-fluid saturation. Interior compositions solve
equality of pressure and both component fugacities, using bounded
density/composition coordinates and several EOS-derived starting points.

## Units and entropy convention

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is in angstrom; `epsilon_K` is epsilon/k in K; molar masses
are supplied in g/mol. Internally, molecular density is in angstrom^-3.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`; Boltzmann's constant is consequently R/N_A.
These replace the rounded constants in the Fortran source.

Let `a = Ares/(RT)`, and let `a_T` denote its derivative at fixed density
and composition:

- `Ares_J_mol = RT a`.
- `Hres_J_mol = RT[-T a_T + Z - 1]`.
- `Sres_J_mol_K = R[-T a_T - a]`, with a same-T, same-density ideal reference.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R log(Z)`, with a same-T, same-P ideal reference.
- `Gres_J_mol = RT[a + Z - 1 - log(Z)]`.

The frozen public entropy rows satisfy
`Sres = (Hres - Ares)/T - R(Z - 1)`, identifying the same-density
convention. The separate TP entropy implements Appendix A.47–A.50 and
satisfies `Gres = Hres - T*Sres_TP`.

## Equations and numerics

The implementation retains the source's full-precision dispersion
coefficients, temperature-dependent effective diameters, hard-sphere
mixture moments, hard-chain term, and Lorentz–Berthelot combining rules
with symmetric `kij`. It includes the documented reciprocal correction
to Appendix A.11.

All thermodynamic properties derive from one residual Helmholtz energy
function. Internal forward differentiation provides density, temperature,
and unconstrained composition derivatives, plus the second density
derivative. Composition normalization is imposed on input, not during
differentiation.

Density solving partitions the EOS using numerically resolved spinodals
and uses safeguarded Newton/bisection inside pressure brackets. The
packing fraction is bounded by pi/(3sqrt(2)), following the supplied
paper's close-packing limit. Bubble candidates must have positive pressure,
mechanically stable densities, matching liquid/vapor density branches,
and distinct phases.

Parameter vectors must have matching lengths. Mole fractions must be
nonnegative and sum to one within 1e-8; only roundoff-sized discrepancies
are normalized. Segment numbers, diameters, and molar masses must be
positive; segment energies may be zero. `kij` must be finite, symmetric,
and have zero diagonal.

Invalid inputs raise clear argument/domain errors. An unresolved state
density raises `ConvergenceError`. Unsuccessful bubbles return
`converged=false`, NaN physical outputs, and a message. Very narrow
spinodal intervals, critical coalescence, and extreme parameter ranges
may remain numerically unresolved.

## Provenance and self-review

Scientific source: Gross and Sadowski, “Perturbed-Chain SAFT: An Equation
of State Based on a Perturbation Theory for Chain Molecules,”
Industrial & Engineering Chemistry Research 40 (2001), 1244–1260,
DOI 10.1021/ie0003887; supplied Appendix A and Gross Fortran routines.

The migration removes COMMON blocks, fixed array capacities, implicit
typing, file-driven parameters, and the stand-alone driver's inconsistent
calls. Caloric properties and chemical potentials are computed directly
from the common Helmholtz function.

`test/runtests.jl` supplies checks for all 20 frozen public states,
hard-sphere and dilute limits, independent thermodynamic differences,
component permutation, bubble fugacity equality, pure endpoints, and
invalid inputs. Reference fixtures appear only in tests.

Final submission identifiers: manifest `submission.toml`, entry
`src/GrossPCSAFT.jl`, module `GrossPCSAFT`. Reasoning-based self-review
covered equations, derivatives, units, root selection, entropy
conventions, interfaces, and failure paths. Compilation and tests were
not executed because this delivery attempt was tool-free.