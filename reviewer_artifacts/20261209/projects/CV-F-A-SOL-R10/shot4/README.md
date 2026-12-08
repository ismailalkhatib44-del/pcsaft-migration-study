# PCSAFT

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating perturbed-chain SAFT equation of state for pure fluids and
binary mixtures.

Only Julia Base is used. External units are kelvin, pascal, mol/m³, kg/m³,
joule/mol, and joule/(mol K). Segment diameters are supplied in angstrom and
energy parameters as `epsilon/k` in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

The entry points are declared in `submission.toml`:

- `evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, phase)`
- `evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)`
- `bubble_point(T, x, m, sigma, epsilon, masses, kij)`

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` as its phase
selector and returns density, compressibility, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and convergence
status.

The residual entropy convention is:

    Sres/R = -T*(∂ares/∂T)_rho,x - ares

Bubble points use separate liquid and vapor density roots. The primary solver
uses fugacity-ratio composition iteration with logarithmic pressure bracketing.
If that branch is interrupted or poorly conditioned, a coupled pressure and
vapor-composition solver enforces both component fugacity equalities directly,
while requiring distinct positive liquid and vapor densities.

Inputs are validated for dimensions, finite positive physical parameters,
normalized nonnegative composition, and symmetric zero-diagonal interaction
matrices.