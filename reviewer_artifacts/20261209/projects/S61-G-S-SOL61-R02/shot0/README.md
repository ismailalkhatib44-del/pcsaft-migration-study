# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. Only Julia standard libraries
are used. Component parameters are always supplied explicitly.

## Loading and use

From the project directory:

    julia --project=. examples/basic.jl

Alternatively:

    using PCSAFT
    s = evaluate_state(
        298.15, 1.0e7, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")

The frozen evaluator can load `src/PCSAFT.jl` directly with `include`.
`submission.toml` identifies module `PCSAFT` and its three entry functions.

Interfaces:

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase)
    evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij)

Results are NamedTuples. State results include molar and mass density,
full compressibility factor `Z`, residual Helmholtz energy, enthalpy,
entropy, Gibbs energy, `lnphi`, packing fraction, all detected stable
density roots, calculated pressure, and `converged`. Fugacity coefficients
can be obtained with `exp.(s.lnphi)`.

Bubble results include pressure, normalized vapor composition, both molar
densities, and convergence status. Binary composition endpoints and pure
fluids use a pure saturation calculation.

## Units and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
Segment diameters are supplied in angstrom, energy parameters as epsilon/k
in K, and molar masses in g/mol.

Constants are R = 8.31446261815324 J/(mol K),
NA = 6.02214076e23 mol^-1, and kB = R/NA.
Internal molecular number densities use angstrom^-3. Molar density
converts to number density by multiplying by NA times 1e-30.

Compositions must be nonnegative and sum to one within 1e-8; accepted
roundoff is normalized. Parameter vectors must match the component count.
Segment numbers, diameters, energy parameters, temperature, pressure, and
molar masses must be positive and finite. Symmetric kij matrices require
zero diagonal. State calculations accept zero mole fractions and return
finite infinite-dilution logarithmic fugacity coefficients where the EOS
is regular. Fixed-density pressure also accepts zero density.

`Ares` compares with the ideal gas at the same temperature and density.
`Hres`, `Sres`, and `Gres` follow Appendix A, including the entropy reference
at the same temperature and pressure:

    Hres/(RT) = -T * (dares/dT)|rho,x + Z - 1
    Sres/R = -T * (dares/dT)|rho,x - ares + log(Z)
    Gres/(RT) = ares + Z - 1 - log(Z)

Consequently Gres = Hres - T*Sres and Gres/(RT) = sum(x .* lnphi).
The public table's displayed compressibility field represents Z-1;
this project returns Z.

## Equations and numerical methods

The implementation follows the supplied Gross and Sadowski (2001)
paper, particularly Appendix A, and retains the full-precision universal
coefficients from the supplied Fortran `PERTPAR`.

Lorentz–Berthelot mixing is applied to the temperature-independent segment
parameters. The temperature-dependent diameters enter the hard-chain
reference and packing moments. The corrected inverse in equation A.11
is used.

A compact internal differentiation implementation obtains pressure,
pressure slope, unconstrained composition derivatives, and the
temperature derivative from a common residual Helmholtz expression.
Composition differentiation includes the explicit chain-term derivative.
This avoids independent, potentially inconsistent implementations of the
pressure, fugacity, and caloric equations.

Density roots are bracketed between detected spinodals and solved by
safeguarded Newton iteration. The search refines slope extrema to resolve
narrow loops. Mechanically unstable roots are excluded. `"vapor"` selects
the lowest stable density, `"liquid"` the highest, and `"stable"` the
minimum Gibbs energy among homogeneous roots at the specified composition.
A single stable root may serve both vapor and liquid requests.

Bubble calculations solve pressure equality and both component fugacity
equalities using logarithmic packing fractions and a vapor-composition
logit. Multiple parameterized initial estimates and damped Newton steps
are used; final densities are checked against the requested branches.
Trivial coincident-phase solutions are excluded.

Packing fractions are restricted below pi/(3*sqrt(2)), with a small
numerical margin. Invalid inputs raise clear errors. Failed homogeneous
density calculations raise an error. Failed bubble calculations return
`converged=false`, NaN numerical outputs, and a reason. A failed search
does not prove that equilibrium is absent. Extremely near-critical,
highly asymmetric, or numerically extreme parameters may require a
different equilibrium algorithm.

The `"stable"` option compares homogeneous density roots; it does not
perform a mixture tangent-plane stability or flash calculation.
Association and polar terms are outside scope.

## Verification and migration notes

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Checks cover invalid inputs, the zero-density limit, selected public
density and Helmholtz references, pressure inversion, thermodynamic
derivatives and identities, identical-component invariance, trace
fractions, binary bubble fugacity equality, and pure endpoints.

The modernization replaces COMMON blocks, fixed array capacities,
unbounded iteration, and the stand-alone test diversion with explicit
inputs and bounded solvers. Caloric outputs are returned directly and
use the thermodynamic definitions rather than uninitialized wrapper
variables.

Finalization note: the manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`. A reasoning-based review checked coefficient multipliers,
units, density and temperature differentiation, unconstrained composition
derivatives, ideal limits, phase selection, equilibrium residuals, and
failure reporting. Under the frozen tool-free envelope, compilation and
tests were not executed; the provided tests are reproducible checks for
the runner.