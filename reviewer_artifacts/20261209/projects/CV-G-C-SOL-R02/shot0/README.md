# PCSAFTModern

A dependency-free Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state for pure fluids and binary mixtures.

The public API is declared in `submission.toml`. Inputs use K, Pa, mol/m³,
J/mol, and J/(mol K), except `sigma_A`, which is in angstrom, and molar mass,
which is supplied in g/mol. `epsilon_K` means epsilon divided by Boltzmann's
constant, in K. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
M = [16.0425]
x = [1.0]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, M, kij, "stable")
p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
```

For a binary bubble point, pass two-component vectors and a symmetric 2-by-2
`kij` matrix:

```julia
b = bubble_point(T, x_liquid, m, sigma, epsilon, M, kij)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. Vapor and liquid select
the lowest- and highest-density roots; stable selects the root with the lower
residual Gibbs energy. Failed numerical calculations return
`converged=false` and NaN scalar results.

`Ares_J_mol` and `Hres_J_mol` are residual molar properties. In agreement
with the supplied public reference convention, `Sres_J_mol_K` is the
fixed-volume residual entropy obtained from the Helmholtz-energy temperature
derivative. Fugacity coefficients include the required pressure conversion
term and are returned as both `lnphi` and `phi`.

The implementation evaluates the published universal dispersion coefficients,
BMCSL hard-sphere reference, chain term, one-fluid mixing rules, and
temperature-dependent segment diameter directly from explicit parameters.
No compound lookup tables or external thermodynamic libraries are used.