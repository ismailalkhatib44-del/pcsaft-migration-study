# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
perturbed-chain SAFT equation of state.

The project uses only Julia Base functionality. Association, polar, and
multipole contributions are outside the supported model.

## Interfaces

```julia
using PCSAFT

state = evaluate_state(
    298.15,                         # temperature, K
    1.0e6,                          # pressure, Pa
    [1.0],                          # mole fractions
    [1.0],                          # segment numbers
    [3.7039],                       # segment diameters, Angstrom
    [150.03],                       # epsilon/k, K
    [16.0425],                      # molar masses, g/mol
    zeros(1, 1),                    # symmetric binary-interaction matrix
    "stable"
)

pressure = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1)
)

bubble = bubble_point(
    298.15,
    [0.5, 0.5],
    [1.0, 2.002],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    zeros(2, 2)
)
```

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in Angstrom. The returned compressibility
factor is `Z`, not `Z - 1`.

The implementation uses

- `R = 8.31446261815324 J/(mol K)`;
- `N_A = 6.02214076e23 mol⁻¹`;
- `1 m³ = 1e30 Å³`.

`m`, `sigma_A`, `epsilon_K`, molar masses, compositions, and `kij` are
explicit inputs. Compositions are normalized internally. `kij` must be
symmetric with a zero diagonal.

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns
molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy,
residual entropy, `lnphi`, `phi`, and `converged`.

`evaluate_pressure` evaluates the EOS at a supplied molar density.

`bubble_point` is for strictly interior binary liquid compositions and
returns pressure, normalized vapor composition, both phase densities, and a
convergence flag.

The density solver searches the physically relevant packing-fraction range
and uses the lowest-density root for vapor, the highest-density root for
liquid, and the lowest residual Gibbs-energy root for the stable phase.