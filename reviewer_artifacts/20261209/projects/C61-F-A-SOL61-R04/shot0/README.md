# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or
two components, based on Gross and Sadowski (2001), equations A.4–A.19 and
the thermodynamic derivatives of residual Helmholtz energy. Only Julia's
standard libraries are used.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.`. No third-party packages are required.

    using PCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
    @assert state.converged
    state.rho_mol_m3
    state.phi

    fixed = evaluate_pressure(T, state.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.5, 0.5],
                          m, sigma, epsilon, mw, kij)
    @assert bubble.converged
    bubble.P_Pa
    bubble.y_vapor

Direct inclusion also works:

    include("src/PCSAFT.jl")
    using .PCSAFT

Inputs are explicit parameters. Component names are not consulted.
Temperatures are K, pressures Pa, densities mol/m³, and component molar
masses g/mol. `sigma_A` is in angstrom; `epsilon_K` is epsilon/k in K.
Composition vectors must be nonnegative and sum to one; small rounding
errors are normalized. `kij` must be finite, symmetric, and have a zero
diagonal. All component parameter entries must be finite and positive.
Fractional segment counts, including values below one, are supported.

Returned energy units are J/mol and entropy units J/(mol K).
`rho_mass_kg_m3` is also supplied by the state function.

Constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol⁻¹. Internal molecular number density is
rho_mol_m3 × N_A × 10⁻³⁰ in angstrom⁻³. Pressure and all external densities
remain SI.

## Thermodynamic conventions

Let a = Ares/(RT), with derivatives taken at fixed molar density and
composition unless stated otherwise.

- Z = 1 + rho (∂a/∂rho).
- Ares = RT a.
- Hres = RT [−T (∂a/∂T) + Z − 1].
- Sres_J_mol_K = −R [a + T (∂a/∂T)].
- Sres_PT_J_mol_K = Sres_J_mol_K + R ln(Z).
- Gres = RT [a + Z − 1 − ln(Z)].

The required entropy output uses the ideal gas at the same temperature and
density, matching the supplied public reference values. The additional
`Sres_PT_J_mol_K` uses the ideal gas at the same temperature and pressure,
as in the paper's A.48.

Fugacity coefficients use unconstrained composition derivatives:

    mu_i_res/(RT) = a + Z - 1 + a_xi - sum(x_j * a_xj)
    ln(phi_i) = mu_i_res/(RT) - ln(Z)

A private forward-mode derivative implementation differentiates the complete
Helmholtz expression, including the explicit composition dependence of the
chain sum and the temperature-dependent segment diameters. The hard-sphere
expression is rearranged to remain regular at zero density.

## Phase calculations and failure reporting

The state calculation brackets density roots on a combined logarithmic and
uniform packing-fraction grid, refines them by bisection, and rejects roots
with negative mechanical slope. `"vapor"` selects the lowest-density root;
`"liquid"` selects the highest-density root. A single mechanically stable
root can serve either request. `"stable"` selects the smallest Gibbs energy
among the homogeneous roots at the specified composition. This selection
does not perform global mixture stability analysis or a flash calculation.

The binary bubble calculation solves pressure equality and both total
chemical-potential equalities with transformed density and composition
variables. Generic pure-component saturation calculations seed adaptive
composition continuation. A damped multistart solve provides a fallback.
Accepted solutions require positive pressure, distinct positive phase
densities, converged equilibrium residuals, and mechanically stable phases.
Pure-composition binary endpoints are supported when saturation exists.

Invalid input raises a descriptive error. Unsuccessful phase calculations
return `converged=false`, NaN properties, and a diagnostic message.
Fixed-density evaluation can represent mechanically unstable homogeneous
states; its convergence flag describes finite EOS evaluation.

Calculations are restricted to packing fractions below π/(3√2). Very narrow
root intervals near critical points can be unresolved by the finite density
grid. Equilibrium searches are numerical and are not guaranteed to discover
every branch in systems with multiple liquid phases. Association, polar
terms, global stability analysis, and ideal-gas caloric contributions are
outside this implementation's scope.

## Self-checks

Run the supplied checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 disclosed homogeneous states, six fugacity examples,
nine binary bubble examples, pressure and entropy derivative identities,
the Gibbs/fugacity identity, component permutation, the zero-density limit,
and invalid inputs. Public rows occur only in the test file.

Reasoning-based review checked the Helmholtz moment reformulation, SI
conversions, complete chain composition derivatives, temperature derivative
signs, entropy reference convention, equilibrium equations, and failure
paths. Compilation and tests were not executed in this frozen tool-free
attempt; the included tests are executable validation, not reported passes.