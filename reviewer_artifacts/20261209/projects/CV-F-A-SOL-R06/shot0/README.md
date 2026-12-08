# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base.

The implementation accepts explicit component parameters:

- segment number `m`
- segment diameter `sigma_A` in angstrom
- segment energy `epsilon_K = epsilon/k` in kelvin
- molar mass in g/mol
- a symmetric zero-diagonal binary interaction matrix `kij`

External thermodynamic units are K, Pa, mol/m³, J/mol, and J/(mol K).
The constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
p = evaluate_pressure(
    298.15, 400.0,
    [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
)
```

## Homogeneous state

```julia
s = evaluate_state(
    298.15, 1.0e6,
    [1.0], [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)
```

The state result contains molar density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, their
logarithms, and `converged`. The phase selector may be `"stable"`,
`"vapor"`, or `"liquid"`.

## Binary bubble point

```julia
b = bubble_point(
    110.0, [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0]
)
```

The bubble result contains pressure, normalized vapor composition,
liquid and vapor molar densities, and `converged`.

The implementation follows Appendix A of Gross and Sadowski (2001).
Pressure uses the analytic density derivative of residual Helmholtz
energy. Fugacity coefficients use numerical derivatives of the
extensive residual Helmholtz energy, preserving thermodynamic
consistency. Temperature derivatives use a fourth-order centered
formula. Density roots are bracketed within the physical packing
fraction interval; stable-root selection minimizes residual Gibbs
energy.

Basic self-checks are provided in `test/runtests.jl`.