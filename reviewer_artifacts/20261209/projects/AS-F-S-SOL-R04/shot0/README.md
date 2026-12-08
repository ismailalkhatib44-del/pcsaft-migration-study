# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). The explicit exception is `sigma_A`, supplied in
angstrom. `epsilon_K` is ε/k in kelvin. The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

Association and polar contributions are intentionally outside the project
scope.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 411.0,
        [1.0], [1.0], [3.7039], [150.03],
        zeros(1, 1)
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15, 1.0e6,
        [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar density, compressibility, residual Helmholtz energy, residual
enthalpy, residual entropy, fugacity coefficients as `lnphi`, and a
convergence flag.

`Sres_J_mol_K` uses the constant-density residual convention

    Sres/R = -T*(∂alpha_res/∂T)_rho,x - alpha_res

which is the convention used by the supplied public reference values.

## Binary bubble point

    kij = [0.0 0.03; 0.03 0.0]
    bubble = bubble_point(
        110.0, [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        kij
    )

The result contains pressure, normalized vapor composition, liquid and vapor
molar densities, and `converged`.

Inputs are dimension-checked, compositions are sum-normalized, and invalid
temperatures, pressures, parameters, compositions, or interaction matrices
raise clear errors. Density solving scans all physical roots below the
closest-packing limit; `"stable"` selects the root with the lowest molar
Gibbs energy.