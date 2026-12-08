# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

External inputs use SI units:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Molar mass: g/mol
- Segment diameter `sigma_A`: Å
- Segment energy `epsilon_K`: ε/k in K
- Returned energies: J/mol
- Returned entropy: J/(mol K)

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Binary segment interactions use
`epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)` and
`sigma_ij = (sigma_i+sigma_j)/2`.

Load the project and call:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

result = evaluate_state(
    298.15, 1.0e6, [1.0], [1.2414], [3.2992], [89.223],
    [28.0134], zeros(1, 1), "stable"
)

fixed = evaluate_pressure(
    298.15, result.rho_mol_m3, [1.0], [1.2414],
    [3.2992], [89.223], zeros(1, 1)
)
```

`evaluate_state` solves the density at the requested pressure and returns
`rho_mol_m3`, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.

`evaluate_pressure` evaluates a fixed-density state.

`bubble_point` accepts a binary liquid composition and returns the isothermal bubble pressure, vapor composition, liquid density, vapor density, and a convergence flag. Compositions are normalized after validation.