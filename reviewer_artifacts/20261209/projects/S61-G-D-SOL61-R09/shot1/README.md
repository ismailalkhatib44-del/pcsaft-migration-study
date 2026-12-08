# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Runtime code uses Julia Base; tests use the standard-library `Test` module.

The scientific basis is Gross and Sadowski, *Industrial & Engineering Chemistry Research* **40** (2001), 1244–1260, DOI: 10.1021/ie0003887, and the supplied Gross Fortran source. Universal coefficients retain the Fortran precision and second-order row multipliers. The complete expression defining `C1` in A.11 is inverted as specified by the source correction.

## Bounded repair

The disclosed failures identify an entropy reference convention mismatch. Within the rounding of the public table, the previous candidate-minus-reference differences equal `R*log(Z)`. Equation A.47 distinguishes residual entropy relative to an ideal gas at the same temperature and molar volume from that at the same temperature and pressure.

`Sres_J_mol_K` now reports the same-temperature, same-density residual entropy used by the public reference values. The previous same-temperature, same-pressure entropy remains available as `Sres_TP_J_mol_K`. The Helmholtz kernel, temperature derivative, pressure, enthalpy, fugacity, Gibbs energy, and equilibrium algorithms are unchanged. No case-specific correction is used.

## Usage

Start Julia with `julia --project=.`:

```julia
using PCSAFT

m = [2.0020, 3.0576]
sigma = [3.6184, 3.7983]
epsilon = [208.11, 236.77]
mass = [44.0956, 86.1754]
kij = zeros(2, 2)
x = [0.5, 0.5]

s = evaluate_state(548.15, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
if s.converged
    p = evaluate_pressure(548.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    println((s.rho_mol_m3, s.Z, s.Sres_J_mol_K, s.Sres_TP_J_mol_K, p.P_Pa))
end

b = bubble_point(300.0, x, m, sigma, epsilon, mass, kij)
if b.converged
    println((b.P_Pa, b.y_vapor))
end
```

Pure-fluid inputs have length one with a `1 × 1` zero interaction matrix. Binary pure endpoints are supported.

## Inputs and outputs

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is in angstrom, `epsilon_K` is the segment energy divided by Boltzmann's constant in K, and molar masses are supplied in g/mol.

Parameter vectors must have matching lengths, finite positive entries, and one or two components. Compositions must be finite, nonnegative, and sum to one within `1e-8`; accepted roundoff is normalized. `kij` must be finite, symmetric, and have a zero diagonal within `1e-12`.

`evaluate_state` returns density, full `Z`, residual Helmholtz energy, enthalpy, both entropy conventions, `lnphi`, and `converged`. Additional outputs are mass density, residual Gibbs energy, reconstructed pressure, packing fraction, and diagnostic text.

`evaluate_pressure` returns pressure, full `Z`, residual Helmholtz energy, `converged`, packing fraction, and the pressure derivative with respect to molar density. Zero density returns ideal limiting values. Mechanically unstable fixed-density states are included.

`bubble_point` returns pressure, normalized vapor composition, liquid and vapor molar densities, and `converged`. It requires pressure and component fugacity equality and rejects collapsed homogeneous solutions.

Invalid inputs raise clear errors. Unsuccessful state or bubble iterations return `converged=false`, NaN result fields, and diagnostic text. Nonfinite EOS values during density discovery can raise a descriptive numerical error.

## Thermodynamic conventions

Constants are `R = 8.31446261815324 J/(mol K)`, exact `N_A = 6.02214076e23 mol⁻¹`, and `k_B = R/N_A`. One cubic angstrom is `1e-30 m³`. Molar masses affect mass density, not the EOS. The public EgiChem displayed compressibility field is `Z−1`; this implementation returns full `Z`.

Let `a = Ares/(RT)` and `aT = da/dT` at fixed molecular density and composition:

- `Hres/(RT) = -T*aT + Z - 1` (A.46).
- `Sres/R = -T*aT - a`, relative to the ideal gas at the same temperature and density.
- `Sres_TP/R = -T*aT - a + log(Z)` (A.47–A.48).
- `Gres/(RT) = a + Z - 1 - log(Z)` (A.50).
- `Gres = Hres - T*Sres_TP`.
- `Hres - T*Sres = Ares + RT*(Z - 1)`.

Thus the entropy field matching the public table must not be substituted directly into the same-pressure Gibbs identity.

A private second-order differentiation scalar differentiates the shared Helmholtz kernel. Composition derivatives treat mole fractions independently before chemical-potential projection. A density-independent rearrangement of the hard-sphere expression handles the dilute limit.

Density searches identify spinodals and solve monotonic pressure intervals with safeguarded Newton iteration below closest packing, `pi/(3*sqrt(2))`. `"vapor"` selects the lowest-density mechanically stable root, `"liquid"` the highest, and `"stable"` the root with lowest Gibbs energy. This selects homogeneous roots at the given composition; it does not perform mixture phase splitting.

Bubble calculations use logarithmic pressure, a vapor-composition log ratio, damped Newton and fugacity-ratio steps, and multiple starting points. Pure saturation and parameter-based volatility estimates initialize the search. Failure can be reported near criticality or when no separated bubble point is found.

## Validation and delivery

Run `julia --project=. test/runtests.jl`.

Included tests cover all 20 public states, both entropy reference identities, pressure round trips, independent finite-difference derivatives, Gibbs and fugacity identities, component permutation, dilute limits, invalid inputs, binary bubble fugacity equality, and pure endpoints. Public reference data appear only in test fixtures.

The manifest is `submission.toml`; the entry file is `src/PCSAFT.jl`, module `PCSAFT`. The disclosed entropy differences and equations A.47–A.50 were checked by reasoning. No tools, compilation, or numerical self-tests were executed during this repair.