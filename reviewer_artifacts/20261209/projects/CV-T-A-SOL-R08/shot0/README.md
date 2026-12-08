# ModernPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state from Gross and Sadowski (2001). It supports explicit pure-component and binary-mixture parameters, homogeneous pressure/density calculations, fugacity coefficients, residual caloric properties, and binary bubble points.

The package uses only Julia standard functionality. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter `sigma_A` is supplied in angstrom and `epsilon_K` is ε/kB in kelvin. Constants are `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

Load directly:

    include("src/ModernPCSAFT.jl")
    using .ModernPCSAFT

Pure methane at 298.15 K and 1 MPa:

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mw, kij, "stable"
    )

Fixed-density pressure:

    pstate = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

N₂–CH₄ bubble point at 110 K:

    xb = [0.5, 0.5]
    mb = [1.2414, 1.0]
    sigmab = [3.2992, 3.7039]
    epsilonb = [89.223, 150.03]
    mwb = [28.0134, 16.0425]
    kijb = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(
        110.0, xb, mb, sigmab, epsilonb, mwb, kijb
    )

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual constant-volume entropy, fugacity coefficients, their logarithms, and a convergence flag. The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.

`evaluate_pressure` returns pressure, `Z`, residual Helmholtz energy, and a convergence flag.

`bubble_point` returns pressure, normalized vapor composition, liquid and vapor molar densities, and a convergence flag.

Inputs are checked for matching dimensions, positive molecular parameters, normalized nonnegative compositions, and symmetric zero-diagonal `kij`. Density roots are bracketed over the physical packing-fraction interval. Bubble calculations additionally require distinct positive liquid and vapor roots.

The implementation was reasoning-checked against the supplied Gross–Sadowski equations, Titan N₂/CH₄ conventions, the twenty disclosed homogeneous-state cases, and the disclosed fugacity and bubble-point interfaces.