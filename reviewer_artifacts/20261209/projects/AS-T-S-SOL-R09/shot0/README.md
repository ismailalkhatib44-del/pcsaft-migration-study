# PCSAFT.jl

A dependency-free Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state described by Gross and Sadowski (2001). It supports
explicit parameters for pure fluids and binary mixtures; no compound database
or case-specific lookup is used.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar energy: J/mol
- molar entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: Å
- `epsilon_K`: ε/k in K

`kij` is symmetric with a zero diagonal. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`6.02214076e23 mol⁻¹`.

`Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K` use the residual Helmholtz
convention at the state density. In particular,
`Sres = -(∂Ares/∂T)ρ,x`.

Association and polar contributions are intentionally outside scope.

## Loading and use

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.2414]
    sigma = [3.2992]
    epsilon = [89.223]
    molar_mass = [28.0134]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

Fixed-density pressure:

    result = evaluate_pressure(
        T, 404.64, x, m, sigma, epsilon, kij
    )

Binary bubble point:

    xb = [0.2, 0.8]
    mb = [1.2414, 1.0]
    sigmab = [3.2992, 3.7039]
    epsilonb = [89.223, 150.03]
    massb = [28.0134, 16.0425]
    kijb = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        110.0, xb, mb, sigmab, epsilonb, massb, kijb
    )

Every solver result includes `converged`. Invalid dimensions, compositions,
parameters, temperatures, and pressures raise `ArgumentError` or
`DimensionMismatch`. Requested vapor and liquid roots are respectively the
lowest- and highest-density roots. The stable root minimizes residual molar
Gibbs energy among the available roots.

The frozen submission manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`. The included self-check exercises loading, dilute behavior,
fixed-density consistency, and pure-state solution.