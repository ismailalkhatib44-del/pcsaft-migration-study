# PCSAFT

A self-contained Float64 Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation for one or two explicitly parameterized
components. Only Julia standard libraries are used. Julia 1.8 or later is
supported.

The evaluator entry is `src/PCSAFT.jl`; interface names are declared in
`submission.toml`.

## Usage

Start Julia with `julia --project=.` from this directory:

    using PCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.5, 0.5]

    state = evaluate_state(
        423.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )
    @assert state.converged
    println(state.rho_mol_m3)
    println(state.lnphi)

    fixed = evaluate_pressure(
        423.15, state.rho_mol_m3, x, m, sigma, epsilon, kij
    )

A binary bubble example:

    bubble = bubble_point(
        300.0, [0.4, 0.6],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2)
    )
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    else
        println(bubble.message)
    end

The entry also supports direct inclusion:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Inputs and outputs

External state quantities use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The explicitly named parameter inputs use:

- `m`: positive segment number, including noninteger values.
- `sigma_A`: positive segment diameter in angstrom.
- `epsilon_K`: epsilon divided by Boltzmann's constant, in kelvin.
- `molar_mass_g_mol`: positive molar mass in g/mol.
- `kij`: finite symmetric matrix with zero diagonal.
- `x`: nonnegative mole fractions summing to one within 1e-8.

Small composition normalization errors are corrected. Zero energy parameters
are accepted for the hard-chain limit. Zero mole fractions are supported.
Invalid dimensions, compositions, parameters, phases, and nonpositive
temperature or state pressure produce clear exceptions.

The constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. The implied Boltzmann constant is R/N_A.
Internal number density is `rho_mol_m3 * N_A * 1e-30`, in angstrom^-3.
Molar mass affects only mass-density conversion.

All public functions return named tuples. The state function returns all
contract fields, `lnphi`, and additional internal energy, Gibbs energy,
mass density, pressure residual, and density-root information.
`Z` is the full compressibility factor, including the ideal-gas value one.

Check `converged` before using a result. Failed phase searches return
`converged=false`, NaN required outputs, and an explanatory message.
Nonfinite evaluations can also produce a clear error.

## Residual-property conventions

Writing `a = Ares/(R*T)` and `aT = da/dT` at fixed density and composition:

- `Ares_J_mol = R*T*a`.
- `Ures_J_mol = -R*T^2*aT`.
- `Hres_J_mol = Ures + R*T*(Z-1)`.
- `Sres_J_mol_K = -R*(a + T*aT)`.
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = R*T*(a + Z-1-log(Z))`.

The required `Sres_J_mol_K` uses the ideal gas at the same temperature and
density. This matches the supplied public reference table. The separately
returned `Sres_TP_J_mol_K` uses the ideal gas at the same temperature and
pressure, corresponding to Appendix A.48. These entropy conventions differ
and should not be interchanged.

Fugacity coefficients use the usual same-temperature, same-pressure ideal
gas reference. Exponentiating `lnphi` gives `phi`.

## Equations and numerics

The model follows Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1
and Appendix A. It implements the hard-sphere, chain, and second-order
dispersion Helmholtz contributions and Lorentz–Berthelot mixing with
constant kij. Association and explicit polar contributions are absent.

Pressure uses the analytical density derivative of the Helmholtz energy.
Temperature and composition derivatives use the included forward
derivative scalar. The composition derivative includes differentiation of
the explicit chain weights in A.4; this avoids the missing explicit
bond-weight term in the printed A.35. The C2 derivative has the negative
sign required by differentiating C1.

The hard-sphere Helmholtz expression is rearranged to remain finite at
zero density. Fixed-density evaluation accepts zero density and returns
the exact ideal-gas limit. A finite negative calculated pressure is a
valid evaluation of the mathematical isotherm and is not marked as a
numerical failure.

Density searches refine detected spinodals and bracket roots on increasing
pressure intervals up to packing fraction 0.7404:

- `"vapor"` chooses the lowest mechanically stable density.
- `"liquid"` chooses the highest mechanically stable density.
- `"stable"` minimizes molar Gibbs energy among those homogeneous roots.

When only one root exists, all three selectors return it. This is
homogeneous branch selection, not a global mixture stability test or flash.

The bubble solver uses multiple parameter-derived starts, damped Newton
steps, pressure equality, and two component chemical-potential equalities.
Its nonlinear Jacobian uses centered numerical differences; thermodynamic
first derivatives themselves use forward differentiation. Accepted
solutions are checked against the liquid and vapor density branches and
component fugacity equality at a common pressure. Pure endpoints use
a saturation-pressure bracket on the outer density branches.

Finite searches cannot guarantee discovery of every phase-equilibrium
solution. Extremely narrow spinodal intervals, unusual multiple equilibria,
and critical states may require a specialized continuation solver.
Bubble candidates whose liquid/vapor density ratio is at most 1.001 are
rejected as insufficiently distinct. Packing fractions at or beyond
pi/(3*sqrt(2)) are rejected.

## Self-checks and submission status

Run the supplied tests with:

    julia --project=. test/runtests.jl

They cover input validation, zero density, the Carnahan–Starling limit,
pressure/Helmholtz consistency, caloric and fugacity identities, component
permutation, identical-component reduction, subcritical density selection,
the twenty supplied public reference states, and binary bubble equilibrium.
Reference rows occur only in the tests.

Reasoning-based review checked units, all Table 1 constants, density and
temperature derivatives, composition differentiation, entropy conventions,
root selection, bubble residuals, and failure reporting. No tools,
compilation, or tests were run during this frozen attempt.

Final submission manifest: `submission.toml`.
Entry file: `src/PCSAFT.jl`.
Executable self-checks: `test/runtests.jl`, supplied but unexecuted.