# Self-contained Julia PC-SAFT

Non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries only. The implementation follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, Table 1 and Appendix A.

The runner entry is `src/PCSAFT.jl`. `submission.toml` identifies module `PCSAFT` and functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

## Usage

Julia 1.9 or later:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)
@assert state.converged

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
@assert pressure.converged

bubble = bubble_point(
    298.15, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2)
)
if bubble.converged
    println((bubble.P_Pa, bubble.y_vapor))
else
    println(bubble.message)
end
```

The project can also be loaded with `using PCSAFT` under `julia --project=.`.

## Interfaces and units

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Component vectors share one order. Compositions must be finite, nonnegative, and sum to one within `1e-8`; small sum errors are normalized. Parameters `m`, `sigma_A`, `epsilon_K`, and molar masses must be finite and positive. Values of `m` below one are permitted. `kij` must be finite, symmetric, and have zero diagonal. Numerical symmetry errors within `1e-12` relative tolerance are averaged.

Temperature is K, pressure is Pa, molar density is mol/m³, and mass density is kg/m³. Energies are J/mol and entropies are J/(mol K). Segment diameters are explicitly in angstrom; energy parameters are epsilon divided by Boltzmann's constant, in K. Molar masses are supplied in g/mol as specified by the interface.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `K_B = R/N_A J/K`
- Molecular number density in Å⁻³ is molar density times `N_A * 1e-30`.

Molar masses affect the additional mass-density output; they do not enter the EOS.

State outputs include every required field and `lnphi`. No exponentiation of fugacity coefficients is required. `Z` is the total compressibility factor; the supplied EgiChem display labelled compressibility factor represents `Z - 1`.

## Thermodynamic conventions

The residual Helmholtz energy is defined relative to an ideal gas at the same temperature and molar density. With reduced energy `a = Ares/(RT)`:

- `Z = 1 + rho * da/drho`
- `Hres/(RT) = -T * da/dT + Z - 1`
- `Sres_J_mol_K = -R * (a + T * da/dT)`
- `Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)`
- `Gres/(RT) = a + Z - 1 - log(Z)`

`Sres_J_mol_K` uses the fixed-density ideal-gas reference consistent with the supplied public entropy values. `Sres_PT_J_mol_K` supplies the pressure-reference entropy from paper equation A.48. `Gres_J_mol` and `lnphi` use the pressure reference.

Composition derivatives hold other mole fractions independent, followed by the correction in A.33. Differentiating the complete Helmholtz energy automatically retains the explicit derivative of the chain coefficient, including the `-(m_k-1)*log(g_kk)` term absent from the printed A.35. The temperature dependence of the effective segment diameter is included.

Association, explicit polar terms, ideal-gas heat capacities, and total caloric properties are outside scope.

## Roots and coexistence

`"vapor"` selects the lowest-density mechanically stable homogeneous pressure root. `"liquid"` selects the highest-density root. With only one root, both select that root. `"stable"` minimizes homogeneous molar Gibbs energy among these roots; it does not perform a mixture phase-split stability calculation.

The density solver uses logarithmic and linear packing-fraction samples, pressure-derivative minima refinement, spinodal bracketing, and safeguarded pressure refinement. It searches below the closest-packing fraction `pi/(3*sqrt(2))`. The fixed-density pressure interface also allows zero density and reports the analytical homogeneous EOS on unstable branches.

Binary bubble calculations solve component fugacity equality in log pressure and vapor-composition logit. Pure saturation estimates initialize damped Newton iterations with multiple starting points. A composition-iteration and bracketed-pressure fallback is also provided. Exact binary endpoints and one-component input use pure-fluid saturation.

A successful bubble result verifies normalized vapor composition, matched pressures, fugacity equality, positive mechanical slopes, and distinct densities. Solutions with a relative density separation below `2e-6` are rejected as unresolved coexistence. Very close critical states or calculations beyond floating-point resolution can therefore return failure.

Malformed inputs raise `ArgumentError` or `DomainError`. Unsuccessful numerical calculations return `converged=false`, NaN numerical fields, and an explanatory `message`. Check the flag before using results.

## Self-checks

Run:

```sh
julia --project=. test/runtests.jl
```

Alternatively run `using Pkg; Pkg.test()` under the project environment.

Tests cover the 20 frozen public states, pressure reconstruction, thermodynamic identities, finite-difference derivative checks, component permutation, pure-component limits, zero-density behavior, invalid inputs, binary fugacity equality, and pure saturation endpoints. Reference rows appear only in the test fixture; production calculations do not recognize compound names or public case identifiers.

Final delivery: manifest `submission.toml`, entry `src/PCSAFT.jl`. Source and tests received a reasoning-based review. No compilation, runtime self-checks, or evaluator tests were executed in the frozen tool-free attempt.