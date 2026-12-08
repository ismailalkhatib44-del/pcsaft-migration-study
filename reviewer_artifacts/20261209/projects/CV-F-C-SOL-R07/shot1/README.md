# PCSAFT.jl

This project implements the non-associating perturbed-chain SAFT equation of
state of Gross and Sadowski (2001) for pure fluids and mixtures. It uses only
the Julia standard library and accepts explicit component parameters.

## Conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are the exception and are supplied in angstrom. `epsilon_K` is
epsilon/k in kelvin. Molar masses are supplied in g/mol. The implementation
uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_AV = 6.02214076e23 mol^-1`
- Lorentz-Berthelot combining rules
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`
- the universal dispersion coefficients in Table 1 of the supplied paper

Association and polar terms are intentionally outside scope.

`Sres_J_mol_K` follows the fixed-volume residual-entropy convention used by
the supplied reference results:

    Sres/R = -T*(∂a_res/∂T)_rho,x - a_res

The pressure-reference entropy departure in equation A.48 of the paper would
add `R*log(Z)` and is not the convention returned by this interface.

## Loading

Activate the project and include the manifest entry file:

    include("src/PCSAFT.jl")
    using .PCSAFT

For methane at 298.15 K and 1 MPa:

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

A fixed-density calculation is:

    result = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

A binary bubble calculation uses the same component ordering in every vector:

    bubble = bubble_point(
        T, x_liquid, m, sigma, epsilon, molar_mass, kij
    )

`evaluate_state` returns molar density, optional mass density, compressibility
factor, residual Helmholtz energy, residual enthalpy, residual entropy,
fugacity coefficients, and a convergence flag. `"vapor"` and `"liquid"`
select the lowest- and highest-density roots; `"stable"` selects the root with
the lowest residual Gibbs criterion.

`evaluate_pressure` returns pressure, compressibility factor, residual
Helmholtz energy, and a convergence flag. `bubble_point` is restricted to
binary systems and returns pressure, normalized vapor composition, both phase
densities, and a convergence flag.

Inputs are checked for dimensional consistency, positivity, normalized
composition feasibility, symmetric `kij`, and zero interaction-matrix
diagonal. Internally, pressure and thermal derivatives use symmetric
five-point numerical differentiation. Density roots are bracketed over the
physical packing-fraction interval, and bubble points enforce component
fugacity equality by nested composition and pressure iteration.

Reasoning-based self-checks covered the ideal-density limit, dimensional
validation, pure and binary parameter paths, residual-property identities,
root ordering, normalized bubble compositions, and failure reporting.