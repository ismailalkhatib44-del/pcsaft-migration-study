# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for one- and two-component systems.

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å, segment energies in K, and molar masses in g/mol.

```julia
include("src/PCSAFT.jl")
using .PCSAFT

state = evaluate_state(
    298.15, 1.0e6, [1.0],
    [1.0], [3.7039], [150.03], [16.0425],
    zeros(1, 1), "stable"
)

pressure = evaluate_pressure(
    298.15, 400.0, [1.0],
    [1.0], [3.7039], [150.03],
    zeros(1, 1)
)
```

The state result includes both `rho_mol_m3` and `molar_density_mol_m3`, plus `mass_density_kg_m3`, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.

The manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`. Only Julia standard-library functionality is used.