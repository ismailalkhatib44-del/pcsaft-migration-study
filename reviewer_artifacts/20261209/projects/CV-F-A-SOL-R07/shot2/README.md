# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state from Gross and Sadowski (2001). It supports pure fluids
and mixtures with explicit component parameters, Lorentz-Berthelot combining
rules, and symmetric binary interaction parameters.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are supplied in angstrom and epsilon values as epsilon/k in kelvin.
The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Load the module directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

Example methane state:

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
    fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

Binary bubble point:

    xliq = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(110.0, xliq, m, sigma, epsilon, mw, kij)

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` root selection
and returns density, compressibility factor, residual Helmholtz energy,
enthalpy, entropy, and fugacity coefficients. The reported residual entropy
uses the fixed-molar-volume reference convention of the supplied public
interoperability data.

`evaluate_pressure` evaluates a fixed-density state. `bubble_point` solves
binary isothermal fugacity equilibrium and uses multiple vapor-composition
starts and relaxation levels to handle strongly asymmetric mixtures.

The implementation validates dimensions, compositions, parameter positivity,
and `kij` symmetry. Density roots are bracketed below the hard-sphere
close-packing limit. Thermodynamic derivatives used for fugacity and caloric
properties are evaluated from the residual Helmholtz energy. The equations and
universal constants follow Appendix A and Table 1 of the supplied Gross and
Sadowski paper.