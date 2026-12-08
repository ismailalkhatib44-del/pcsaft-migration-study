# PCSAFTModern

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and
binary mixtures from explicit component parameters. Association and
polar terms are intentionally outside its scope.

The implementation uses only Julia Base. External units are kelvin,
pascal, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are the
single exception and are supplied in angstrom. `epsilon_K` means
epsilon/k in kelvin. Constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

## Load

From the project directory:

    julia --project=. -e "using PCSAFTModern"

The discovery manifest is `submission.toml`; its entry file is
`src/PCSAFTModern.jl`.

## Homogeneous state

    using PCSAFTModern

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.043]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
Returned properties include molar and mass density, `Z`, residual
Helmholtz energy, residual enthalpy, residual entropy, and fugacity
coefficients.

`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
same temperature and molar density, matching the supplied public
reference convention. `Sres_TP_J_mol_K` is also returned and applies
the `R*log(Z)` pressure-reference conversion.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 411.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
    )

## Binary bubble point

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    molar_mass = [16.043, 44.0956]
    kij = zeros(2, 2)

    bubble = bubble_point(
        300.0, [0.5, 0.5], m, sigma, epsilon, molar_mass, kij
    )

Compositions are sum-normalized. Invalid dimensions, nonpositive
thermodynamic inputs, nonsymmetric interaction matrices, and invalid
compositions raise clear errors. Root-finding failures are reported
with `converged = false`.

The implementation was self-reviewed against the supplied Appendix A
equations, universal coefficient table, SI conversion rules, pure-state
root selection, mixture fugacity conditions, and the frozen public
state conventions.