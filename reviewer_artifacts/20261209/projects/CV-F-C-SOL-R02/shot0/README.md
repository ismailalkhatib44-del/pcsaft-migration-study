# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) perturbed-chain SAFT equation of state. It supports
pure fluids and mixtures from explicit component parameters and uses only
the Julia standard library.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is in angstrom and `epsilon_K` is epsilon/k in kelvin.
The constants are:

- `R_GAS = 8.31446261815324 J/(mol K)`
- `AVOGADRO = 6.02214076e23 mol⁻¹`
- `1 m³ = 10³⁰ Å³`

Association and polar contributions are not included. Binary parameters
use `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)` and
`sigma_ij = (sigma_i+sigma_j)/2`.

`Sres_J_mol_K` is the constant-volume residual entropy used by the supplied
reference results:

`Sres/R = -T*(∂(Ares/(nRT))/∂T)_rho,x - Ares/(nRT)`.

## Loading

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Example

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma_A = [3.7039]
    epsilon_K = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma_A, epsilon_K, molar_mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        T, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
    )

For a binary bubble point, pass two entries in every component vector and a
symmetric 2×2 `kij` matrix:

    bubble = bubble_point(
        T, [0.5, 0.5], m, sigma_A, epsilon_K, molar_mass, kij
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns
density, compressibility factor, residual Helmholtz energy, residual
enthalpy, residual entropy, fugacity coefficients, and convergence status.
Invalid dimensions, parameters, and compositions raise clear argument
errors. Failed nonlinear calculations return `converged=false` with
non-finite result fields.