# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components. Runtime code uses only Julia Base. The supplied tests use the standard-library `Test` module.

The scientific basis is Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI: 10.1021/ie0003887, together with the supplied Gross Fortran implementation. Universal coefficients retain the Fortran precision and its row multipliers for the second-order dispersion coefficients. The complete expression defining `C1` in equation A.11 is inverted, as specified by the source correction.

## Usage

Run Julia from this project directory with `julia --project=.`.

```julia
using PCSAFT

# Propane / n-hexane; component order is identical in every input.
m       = [2.0020, 3.0576]
sigma_A = [3.6184, 3.7983]
epsilon = [208.11, 236.77]
mass    = [44.0956, 86.1754]
kij     = zeros(2, 2)
x       = [0.5, 0.5]

state = evaluate_state(
    548.15, 2.0e6, x, m, sigma_A, epsilon, mass, kij, "stable"
)

if state.converged
    pressure = evaluate_pressure(
        548.15, state.rho_mol_m3, x, m, sigma_A, epsilon, kij
    )
    println((state.rho_mol_m3, state.Z, state.lnphi, pressure.P_Pa))
end

bubble = bubble_point(300.0, x, m, sigma_A, epsilon, mass, kij)
if bubble.converged
    println((bubble.P_Pa, bubble.y_vapor))
end
```

For a pure fluid, pass vectors of length one and a `1 × 1` zero interaction matrix. A binary composition may contain a zero mole fraction. Bubble calculations at pure endpoints use the active component's saturation calculation.

## Inputs and outputs

Temperatures are K, pressures Pa, and molar densities mol/m³. `sigma_A` is in angstrom, `epsilon_K` is the segment energy divided by Boltzmann's constant in K, and molar-mass inputs are g/mol. `m` is a positive, potentially noninteger segment number. Compositions must be finite, nonnegative, and sum to one within `1e-8`; accepted roundoff is normalized. Parameter vectors must agree in length. `kij` must be finite, symmetric, and have a zero diagonal within `1e-12`.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs include `rho_kg_m3`, `Gres_J_mol`, reconstructed `P_Pa`, packing fraction `eta`, and a diagnostic `message`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, plus packing fraction and the pressure derivative with respect to molar density. It accepts zero density and returns the ideal limiting values. Fixed-density evaluations include mechanically unstable portions of an isotherm, which can have negative pressure or pressure slope.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. It solves both component fugacity-equality equations and rejects collapsed homogeneous solutions.

Invalid inputs raise `ArgumentError` or `DomainError`. Unsuccessful state or bubble iterations return `converged=false`, NaN result fields, and diagnostic text. Nonfinite EOS values encountered during root discovery can raise a descriptive numerical error.

## Scientific and numerical conventions

Constants are `R = 8.31446261815324 J/(mol K)`, exact `N_A = 6.02214076e23 mol⁻¹`, and `k_B = R/N_A`. One cubic angstrom is `1e-30 m³`. Molar masses affect mass density, not the EOS.

`Z` is the full compressibility factor. The supplied EgiChem field displayed as compressibility is `Z−1`.

The reduced Helmholtz energy is `a = Ares/(RT)` at the state's temperature and density. With its temperature derivative taken at fixed molecular density and composition:

- `Hres/(RT) = -T * da/dT + Z - 1`.
- `Sres/R = -T * da/dT - a + log(Z)`, the residual entropy at `(T,P)`.
- `Gres/(RT) = a + Z - 1 - log(Z)`.

A private second-order differentiation scalar applies chain rules to the shared Helmholtz kernel. Composition derivatives treat mole fractions independently before applying the chemical-potential projection. Polynomial evaluation and a density-independent rearrangement of the hard-sphere expression handle the dilute limit.

Density searches use logarithmic and linear packing-fraction samples, refine derivative minima and spinodals, and solve pressure roots with safeguarded Newton iteration. Search densities remain below closest packing, `pi/(3*sqrt(2))`. `"vapor"` chooses the lowest-density mechanically stable root; `"liquid"` chooses the highest. `"stable"` selects the root with the lowest Gibbs energy at the specified composition. This is homogeneous-root selection; mixture phase splitting requires a separate equilibrium calculation.

Bubble calculations use logarithmic pressure, vapor composition expressed through its log ratio, damped Newton and fugacity-ratio steps, and multiple starting points. Pure saturation pressures and a parameter-based volatility estimate provide initialization only. Every accepted result is calculated from PC-SAFT and satisfies pressure and fugacity residual checks. Calculations can report failure near criticality, at unrepresentable saturation pressures, or when no separated bubble point is found.

## Validation and delivery

Run the supplied checks with:

```text
julia --project=. test/runtests.jl
```

The tests include all 20 supplied public reference states, pressure round trips, independent finite-difference derivative checks, Gibbs and fugacity identities, component permutation, dilute limits, input rejection, binary bubble fugacity equality, and pure endpoints. Public results are rounded; comparison tolerances also accommodate the legacy constants. Reference rows and component names occur only in test fixtures, never in runtime case selection.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, module `PCSAFT`. This artifact was reviewed by reasoning under the frozen tool-free envelope. Compilation and numerical self-tests were not executed before submission.