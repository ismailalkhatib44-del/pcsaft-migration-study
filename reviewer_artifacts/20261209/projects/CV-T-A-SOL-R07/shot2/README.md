# PCSAFTTitan

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for explicit one- and
two-component parameter sets.

The submission manifest is `submission.toml`, and the entry file is
`src/PCSAFTTitan.jl`. The public API provides homogeneous-state,
fixed-density pressure, fugacity-coefficient, and isothermal binary
bubble-point calculations.

Only Julia standard functionality is used.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/kB in kelvin,
and molar masses are supplied in g/mol.

Constants and mixing rules:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `sigma_ij = (sigma_i + sigma_j)/2`
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`

Association and polar terms are outside scope. Residual entropy is
evaluated from the temperature derivative of residual Helmholtz
energy at fixed molar density and composition.

## Usage

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

    fixed_rho = evaluate_pressure(
        298.15, 3431.49, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
    )

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Invalid inputs
raise argument or dimension errors. Numerically unsuccessful state and
bubble calculations return `converged=false`.

The bubble solver initializes vapor composition from liquid fugacity
coefficients. It therefore avoids the spurious `y=x` fixed point and
supports asymmetric mixtures whose liquid or vapor composition has
only one valid EOS density root. Final results must still have
normalized positive compositions and distinct positive liquid and
vapor densities.

The implementation follows Gross and Sadowski (2001), including
temperature-dependent segment diameters, the hard-chain reference
contribution, second-order dispersion contribution, published
universal coefficients, conventional one-fluid mixing rules, and the
thermodynamic fugacity relation.