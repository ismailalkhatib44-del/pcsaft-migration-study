# PCSAFT.jl

This project implements the non-associating perturbed-chain SAFT equation of
state of Gross and Sadowski (2001) for pure fluids and binary mixtures. It uses
only Julia Base and explicit component parameters.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`.
External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter
is the sole non-SI input and is supplied in Å. Constants are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Example:

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon,
                           molar_mass, kij, "stable")
    fixed_density = evaluate_pressure(T, state.rho_mol_m3,
                                      x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, [0.5, 0.5], m, sigma, epsilon,
                          molar_mass, kij)

`evaluate_state` returns density, compressibility factor, residual Helmholtz
energy, residual enthalpy, fixed-volume residual entropy, fugacity
coefficients, their logarithms, and a convergence flag. Vapor and liquid
requests select the lowest- and highest-density roots; stable requests select
the root with the lowest residual Gibbs energy.

`evaluate_pressure` evaluates pressure and residual Helmholtz energy directly
at a specified density. `bubble_point` enforces equality of component
fugacities and returns normalized vapor composition and both phase densities.

Inputs are checked for dimensions, positivity, composition validity, symmetric
`kij`, and zero interaction-parameter diagonal. The implementation was
self-reviewed against the paper's Appendix A identities: pressure is the
density derivative of residual Helmholtz energy, fugacity is obtained from the
fixed-volume extensive Helmholtz derivative, and caloric properties use a
fourth-order centered temperature derivative. Root pressure residuals and
bubble fugacity residuals are used as internal convergence criteria.