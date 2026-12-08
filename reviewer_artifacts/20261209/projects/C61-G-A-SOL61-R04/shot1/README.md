# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two components. Only Julia standard libraries
are used. Component parameters are supplied explicitly.

Load with `using PCSAFT` under this project's environment, or use
`include("src/PCSAFT.jl"); using .PCSAFT`.

## Inputs and units

All functions take temperature in K and mole fractions summing to one.
Use pressure in Pa, molar density in mol/m³, molar masses in g/mol,
segment number `m`, segment diameter `sigma_A` in angstrom, and
`epsilon_K = epsilon/k` in K. `kij` must be a symmetric matrix with zero
diagonal. Returned mass densities are kg/m³; residual energies are J/mol;
residual entropy is J/(mol K).

The constants are `R = 8.31446261815324 J/(mol K)` and
`NA = 6.02214076e23 mol⁻¹`. The equivalent Boltzmann constant is `R/NA`.
Internally, molecular number density is `rho_mol_m3 * NA * 1e-30` in Å⁻³.

Example:

    using PCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2e6, x, m, sigma, epsilon,
                           masses, kij, "stable")
    @assert state.converged
    state.rho_mol_m3, state.Z, state.phi
    state.Ares_J_mol, state.Hres_J_mol, state.Sres_J_mol_K
    state.Sres_TP_J_mol_K, state.Gres_J_mol

    fixed = evaluate_pressure(298.15, state.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon,
                          masses, kij)
    @assert bubble.converged
    bubble.P_Pa, bubble.y_vapor

For a pure fluid, provide length-one vectors and a `zeros(1,1)` interaction
matrix. All required interfaces return named tuples. Inspect `converged`
before using their results. Invalid inputs throw descriptive errors;
unsuccessful iterative calculations return `converged=false` and a message.

## Scientific conventions and algorithms

The residual Helmholtz energy follows Appendix A.3–A.19 of Gross and
Sadowski, Industrial & Engineering Chemistry Research 40 (2001),
1244–1260, DOI 10.1021/ie0003887, using the supplied full-precision Fortran
dispersion coefficients. The expanded expression in A.11 is inverted,
as explicitly corrected in the supplied source.

A private scalar automatic differentiation type obtains first and second
density derivatives, temperature derivatives at fixed density, and
unconstrained composition derivatives. Pressure, caloric properties,
and fugacity therefore share one Helmholtz function. The hard-sphere
expression is algebraically rearranged to remain regular at zero density.

`Z` is the complete compressibility factor, including its ideal value of
one. `Ares_J_mol` and `Sres_J_mol_K` compare with an ideal gas at the same
temperature, density, and composition. This entropy convention matches
the supplied public reference table. For reduced Helmholtz energy
`ares = Ares/(R*T)`, with `dares/dT` evaluated at fixed density:

    Hres/(R*T) = -T * dares/dT + Z - 1
    Sres/R = -T * dares/dT - ares
    Sres_TP/R = Sres/R + log(Z)
    Gres/(R*T) = ares + Z - 1 - log(Z)

The additional field `Sres_TP_J_mol_K` uses the ideal-gas reference at
the same temperature and pressure, as in paper A.47–A.48.
`Gres_J_mol` uses that pressure reference (A.50), so the corresponding
identity is `Gres = Hres - T*Sres_TP`. The same-density entropy also
satisfies `Sres = -(d Ares/dT)` at fixed density and composition.

Fugacity uses A.32–A.45. Composition derivatives do not renormalize
individually perturbed mole fractions. Zero mole fractions are supported
in homogeneous calculations, including their limiting fugacity coefficients.

Density solving locates pressure stationary points and brackets roots on
mechanically stable intervals below segment close packing.
`"vapor"` chooses the lowest density root; `"liquid"` chooses the highest.
With a single root, both select it. `"stable"` minimizes Gibbs energy
among density roots at the supplied composition; it does not perform a
global mixture stability analysis against other compositions.

Binary bubble solving uses logarithmic pressure and a logistic vapor
composition, safeguarded Newton iteration, and fugacity-ratio substitution.
It checks pressure and component fugacity residuals and rejects collapsed
phase splits. Binary pure-composition endpoints use a saturation bracket.
No association, polar terms, general flash, or liquid–liquid equilibrium
solver is included.

A finite scan cannot guarantee discovery of arbitrarily narrow stationary
intervals. Extremely near criticality, phase separations below a relative
density difference of `1e-4` are considered unresolved. Such calculations
can return failure rather than a spurious converged phase split.

## Repair and verification

The disclosed entropy differences are explained by the `R*log(Z)`
conversion between the two ideal-gas reference states in paper A.47.
The required entropy field now reports the same-density convention;
the pressure-reference entropy remains available under its explicit name.
The Helmholtz function, enthalpy, Gibbs energy, density solver, fugacity
calculation, and bubble solver retain their prior implementation.

Run `julia --project=. -e 'using Pkg; Pkg.test()'`.

The test suite contains all 20 supplied density/caloric reference states,
all six fugacity examples, all nine binary bubble examples, thermodynamic
identities, pressure round trips, zero-density behavior, and invalid-input
checks. Entropy checks distinguish the two reference conventions and
include a fixed-density temperature derivative of dimensional Ares.
Reference numbers occur only in tests.

This repair was checked algebraically against A.47–A.50 and the disclosed
entropy discrepancies. No tools, compilation, or numerical tests were
used during this repair attempt.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, module `PCSAFT`.