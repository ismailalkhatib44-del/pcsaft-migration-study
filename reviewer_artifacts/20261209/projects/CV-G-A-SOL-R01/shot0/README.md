# GrossPCSAFT

`GrossPCSAFT` is a dependency-free Julia implementation of the original
non-associating Gross-Sadowski (2001) perturbed-chain SAFT equation of
state. It supports pure fluids and binary mixtures using explicit component
parameters.

The public entry points are:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Inputs and outputs use K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K), except
that `sigma_A` is explicitly in angstrom and `epsilon_K` is epsilon divided
by Boltzmann's constant in kelvin. Mole fractions are sum-normalized.
`kij` must be symmetric with a zero diagonal. The accepted state phases are
`"stable"`, `"vapor"`, and `"liquid"`.

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`. Residual Helmholtz, enthalpy, and entropy
follow Appendix A of Gross and Sadowski. Fugacity coefficients are computed
from the residual chemical-potential derivative at constant volume.

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, mw, kij
    )

Density calculations locate physical pressure roots and select the lowest
root for vapor, the highest root for liquid, or the lowest residual-Gibbs
root for stable states. Failure to find a valid root or distinct bubble
phases is reported with `converged = false`.

The submission manifest is `submission.toml`; the entry file is
`src/GrossPCSAFT.jl`. Internal consistency checks include pressure closure,
positive compressibility, normalized bubble compositions, fugacity
equality, and distinct positive liquid and vapor densities.