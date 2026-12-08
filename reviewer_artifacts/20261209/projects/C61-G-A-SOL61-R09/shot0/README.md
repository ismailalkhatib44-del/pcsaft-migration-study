# PCSAFT

Self-contained Julia implementation of non-associating Gross–Sadowski
PC-SAFT for one or two components. It uses Julia Base only; the test suite
uses the standard-library `Test` module.

## Usage

Start Julia with `julia --project=.` and load the package:

```julia
using PCSAFT

# Explicit N2 / CH4 parameters from the supplied fixture.
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.03]    # epsilon/k, K
mass = [28.0134, 16.0425]     # g/mol
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    298.15, 2e6, [0.5, 0.5], m, sigma, epsilon, mass, kij, "stable"
)
s.rho_mol_m3
s.Z
s.phi
s.Hres_J_mol

p = evaluate_pressure(
    298.15, s.rho_mol_m3, [0.5, 0.5], m, sigma, epsilon, kij
)

b = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mass, kij
)
b.converged
b.P_Pa
b.y_vapor
```

One-component calls use length-one vectors and a `zeros(1,1)` interaction
matrix. All vectors follow the same component order. Mole fractions must
be nonnegative and sum to one; rounding errors within `1e-8` are normalized.
Component parameters are supplied directly, without a compound database.

External temperatures, pressures, molar densities, mass densities and
energies use K, Pa, mol/m3, kg/m3 and J/mol. Entropies use J/(mol K).
Segment diameters use angstrom, energy parameters use K, and the required
molar-mass argument uses g/mol. Segment numbers and diameters must be
positive; energy parameters may be zero. Interaction matrices must be
finite, symmetric and have zero diagonal.

## Thermodynamic conventions

`Z` is the total compressibility factor. The public reference column
labelled “Compressibility factor” displays `Z-1`.

`Ares_J_mol` is the Helmholtz departure from the ideal gas at the same
temperature and density. `Hres_J_mol` is the enthalpy departure from the
ideal gas at the same temperature.

The supplied public entropy values use the same-temperature,
same-density ideal-gas reference. Accordingly:

- `Sres_J_mol_K = R*(-T*dares_dT - ares)`.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)` provides the
  same-temperature, same-pressure reference, following Eq. A.47.
- `Gres_PT_J_mol = Ares_J_mol + R*T*(Z-1-log(Z))`.
- `Hres_J_mol - T*Sres_PT_J_mol_K = Gres_PT_J_mol`.

Here `ares` is the dimensionless residual Helmholtz energy.
Temperature derivatives hold molecular density and composition fixed.
Fugacity coefficients follow Eqs. A.32–A.33, with independent composition
derivatives before enforcing the composition sum.

Constants are `R = 8.31446261815324 J/(mol K)` and
`NA = 6.02214076e23 mol^-1`. Internally molecular density is expressed in
angstrom^-3, with `rho_number = rho_molar*NA*1e-30`.

## Numerical behavior

The hard-chain and dispersion Helmholtz terms follow Appendix A of
Gross and Sadowski (2001), DOI `10.1021/ie0003887`. Full-precision dispersion
coefficients come from the supplied Fortran `PERTPAR`. The documented
Eq. A.11 inverse is applied.

A private scalar automatic-differentiation implementation propagates first
and second derivatives through the Helmholtz expression. Pressure,
pressure derivatives, fugacity and caloric properties therefore share one
thermodynamic potential. The hard-sphere expression is rearranged to
remain regular at zero density.

Density searches locate pressure extrema, then solve on increasing
pressure branches with bracketed Newton iteration. `"vapor"` selects the
lowest mechanically stable density root; `"liquid"` selects the highest.
`"stable"` minimizes Gibbs energy among homogeneous density roots at the
specified composition. This selection does not perform mixture
composition stability analysis or a flash calculation.

Bubble calculations solve both log-fugacity equations in log pressure and
vapor-composition log odds. They use parameter-derived initial guesses,
damped Newton steps, regularized fallback steps and explicit branch
checks. A collapsed single-phase solution cannot be reported as a
converged bubble point. Pure-composition endpoints use a saturation
calculation.

Invalid inputs raise clear errors. An unresolved homogeneous density
raises a `DomainError`. An unresolved bubble returns `converged=false`,
a diagnostic message, and NaN pressure/densities. Inspect `converged`
before using bubble results. Numerical searches are finite and cannot
guarantee resolution arbitrarily close to a critical point.

Fixed-density pressure evaluation also permits mechanically unstable or
negative-pressure states and reports `mechanically_stable` separately.
Its `converged` flag indicates successful evaluation. Zero density returns
the ideal-gas limit.

Association, polar interactions, solids and ideal-gas caloric properties
are outside scope. All working arrays are local to calls.

## Self-checks and submission

Run the supplied tests with:

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

The tests cover all 20 public density/Z/caloric rows, six fugacity rows,
nine bubble rows, thermodynamic identities, derivative consistency,
component-order reversal, zero density and invalid inputs. Reference
values appear only in tests.

The frozen tool-free attempt permitted no execution, compilation or test
feedback. These tests have not been run. The reasoning-based review
checked coefficient indexing and legacy multipliers, unit conversions,
the Eq. A.11 correction, independent composition derivatives, entropy
references, zero-density limits, root bracketing and rejection of
collapsed phase-equilibrium solutions. It also checked that differentiating
the explicit chain-composition factor retains the
`-(m_k-1)*log(g_kk)` term.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT` and the three required functions.