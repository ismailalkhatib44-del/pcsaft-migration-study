# PC-SAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state of Gross and Sadowski.

The implementation supports one- and two-component systems with explicit parameters:

- `m`: segment number
- `sigma_A`: segment diameter in angstrom
- `epsilon_K`: segment energy parameter divided by Boltzmann's constant
- `molar_mass_g_mol`
- symmetric zero-diagonal `kij`

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. The implementation uses `R = 8.31446261815324 J/(mol K)`, exact SI Avogadro constant `NA = 6.02214076e23 mol^-1`, and `kB = R/NA`.

```julia
using PCSAFT

s = evaluate_state(
    298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
    [16.0425], zeros(1, 1), "stable"
)

p = evaluate_pressure(
    298.15, 400.0, [1.0], [1.0], [3.7039], [150.03],
    zeros(1, 1)
)

b = bubble_point(
    300.0, [0.5, 0.5], [1.0, 2.0],
    [3.70, 3.62], [150.0, 208.1],
    [16.04, 44.10], zeros(2, 2)
)
```

The returned state contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and `converged`. Pressure and bubble calculations return the fields specified by the submission contract.