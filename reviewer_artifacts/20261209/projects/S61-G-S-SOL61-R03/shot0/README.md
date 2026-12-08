# GrossPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one
or two explicit components. No external packages, executable calls,
component database, or reference-result lookup are used by the model.

Julia 1.9 or newer is supported. From this project directory:

```julia
using GrossPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]
x = [0.4, 0.6]

s = evaluate_state(300.0, 5e6, x, m, sigma, epsilon, mass, kij, "stable")
q = evaluate_pressure(300.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

s.rho_mol_m3
s.Z
s.lnphi
s.Hres_J_mol
```

Launch Julia with `julia --project=.`. Alternatively, include
`src/GrossPCSAFT.jl` and use `.GrossPCSAFT`.

For a binary bubble point:

```julia
m = [2.0020, 3.0576]
sigma = [3.6184, 3.7983]
epsilon = [208.110, 236.770]
mass = [44.0956, 86.1754]
kij = zeros(2, 2)

b = bubble_point(300.0, [0.4, 0.6], m, sigma, epsilon, mass, kij)
if b.converged
    println((b.P_Pa, b.y_vapor))
else
    println(b.reason)
end
```

## Interface and conventions

The discovery manifest is `submission.toml`; its entry file is
`src/GrossPCSAFT.jl`, and its module is `GrossPCSAFT`.

All public functions return named tuples. Arguments follow the frozen
contract, in its stated order. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). The explicit exceptions are segment
diameters in angstrom and input molar masses in g/mol.
`epsilon_K` means epsilon divided by Boltzmann's constant.

The constants are R = 8.31446261815324 J/(mol K) and
Avogadro's constant = 6.02214076e23 mol⁻¹. Internally, number densities
are molecules/angstrom³; the conversion from mol/m³ is
rho_A = rho_mol_m3 * Avogadro * 1e-30.

`Z` includes the ideal contribution of one. The supplied public table's
displayed compressibility field is Z minus one.

Residual Helmholtz energy uses the ideal gas at the same T and density.
Residual enthalpy and entropy use the ideal gas at the same T and P.
Specifically, with a = Ares/(RT):

- Ares = RT a;
- Hres = RT[-T (da/dT)_rho,x + Z - 1];
- Sres = R[-T (da/dT)_rho,x - a + log(Z)];
- Gres = RT[a + Z - 1 - log(Z)].

`lnphi` contains natural logarithms of fugacity coefficients, including
the infinite-dilution coefficient for a component with zero mole
fraction. Obtain coefficients with `exp.(s.lnphi)` when needed.

Compositions must be finite, nonnegative, and sum to one within 1e-8.
Only this small sum discrepancy is normalized. Parameters and molar
masses must be finite and positive; segment numbers below one are
supported. `kij` must be finite, symmetric, and have a zero diagonal.
Input arrays are copied and never modified.

## Solving behavior

Density solving partitions pressure into mechanically stable intervals
using pressure extrema, then applies safeguarded Newton/bisection.
The domain ends just below pi/(3 sqrt(2)) in packing fraction.

`"vapor"` chooses the lowest-density mechanical root; `"liquid"` chooses
the highest. They coincide when there is only one root. `"stable"`
chooses the root with minimum Gibbs energy at the specified composition.
This is homogeneous branch selection; it does not perform a global
mixture stability analysis or a flash calculation.

Fixed-density pressure evaluation permits mechanically unstable states
and reports `mechanically_stable`. Zero density returns P = 0, Z = 1,
and Ares = 0. Densities beyond the packing domain are rejected.

The bubble solver enforces both component fugacity equalities using
log pressure and a normalized vapor composition. It uses damped Newton
steps and pressure continuation as a fallback. A converged result
requires distinct vapor and liquid densities and logarithmic fugacity
residuals below 2e-8. Binary endpoints and pure-fluid saturation are
also supported.

Invalid inputs raise `ArgumentError` or `DomainError`. A failed
homogeneous density solve raises `ConvergenceError`. Bubble-point
failure returns `converged=false`, NaN required outputs, and a reason.
Finite iteration counts and density scanning resolution mean difficult
critical or extreme-parameter cases can fail explicitly.

Association, polar terms, solid phases, global phase stability, and
liquid-liquid equilibrium solving are outside this project's scope.

## Scientific basis and review

The implementation follows the supplied Gross and Sadowski (2001)
equations, especially Appendix A.4–A.19, A.22, A.32–A.33, and
A.46–A.50, and retains the full dispersion-coefficient precision in
the supplied Fortran PERTPAR routine.

The reciprocal correction to A.11 is applied. Thermodynamic
derivatives are propagated directly through the same Helmholtz
expression, including the explicit composition derivative of the
chain term and temperature dependence of segment diameters.
The hard-sphere expression is factored to remove zero-density
divisions, and logarithms use `log1p` where appropriate.

The legacy COMMON blocks, uninitialized caloric outputs, TEST driver,
fixed component limits, and unconstrained density iteration have been
replaced with explicit inputs and independently evaluated outputs.

Run the supplied checks with:

```text
julia --project=. test/runtests.jl
```

The checks cover all 20 supplied public states, pressure inversion,
thermodynamic derivative identities, ideal limits, phase selection,
pure saturation, binary bubble fugacity equality, and invalid inputs.
Public comparison tolerances account for rounded observations and
the requested SI constants.

Finalization note: `submission.toml` identifies the manifest and
`src/GrossPCSAFT.jl` is the entry file. A reasoning-based review of
equations, differentiation, units, branch selection, failure handling,
and interfaces was completed. No tools, compilation, or numerical
test execution were available during this frozen attempt; the
self-checks above are supplied for execution by the runner.