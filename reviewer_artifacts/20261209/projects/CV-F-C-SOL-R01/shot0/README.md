# PCSAFT.jl

A dependency-free Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

## Conventions

External units are K, Pa, mol/m³, J/mol, and J/(mol K). Segment diameter
`sigma_A` is supplied in ångström and `epsilon_K` is ε/k in kelvin.
`molar_mass_g_mol` is supplied in g/mol. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`.

Residual entropy uses the same-temperature, same-volume ideal-gas reference:
`Sres/R = -T*(∂ares/∂T)_rho - ares`. Fugacity coefficients use the
constant-temperature, constant-volume residual chemical potential.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Examples

Pure methane at 298.15 K and 1 MPa:

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

Fixed-density pressure:

```julia
p = evaluate_pressure(
    298.15, 411.0,
    [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

Binary bubble point:

```julia
kij = [0.0 0.0; 0.0 0.0]
bub = bubble_point(
    300.0, [0.5, 0.5],
    [1.0, 2.0020], [3.7039, 3.6184], [150.03, 208.11],
    [16.0425, 44.0956], kij
)
```

`evaluate_state` returns density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, log fugacity coefficients, and a
convergence flag. Phase selection accepts `"stable"`, `"vapor"`, or
`"liquid"`. `bubble_point` reports `converged=false` when no separated
liquid–vapor solution can be established.

The implementation evaluates the published hard-chain and dispersion
expressions directly, uses all physical density roots for phase selection, and
does not contain compound-name lookup or case-specific result tables.