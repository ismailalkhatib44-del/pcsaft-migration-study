# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one
or two explicitly parameterized components. Only Julia standard libraries
are used. Julia 1.8 or later is supported.

The implementation follows Gross and Sadowski, *Industrial & Engineering
Chemistry Research* **40** (2001), 1244–1260, Table 1 and Appendix A.
Association, polar contributions, parameter fitting, and mixture flash
calculations are outside scope.

## Loading and usage

From the project directory, start Julia with `julia --project=.`.
No third-party package installation is required.

```julia
using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.03]    # epsilon/k, K
mw = [28.0134, 16.0425]       # g/mol
kij = [0.0 0.03; 0.03 0.0]
x = [0.5, 0.5]

state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mw, kij, "stable")
@assert state.converged
phi = exp.(state.lnphi)

pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                             x, m, sigma, epsilon, kij)

bubble = bubble_point(110.0, x, m, sigma, epsilon, mw, kij)
if bubble.converged
    println((bubble.P_Pa, bubble.y_vapor,
             bubble.rho_liquid_mol_m3, bubble.rho_vapor_mol_m3))
else
    println(bubble.reason)
end
```

For direct inclusion, use `include("src/PCSAFT.jl"); using .PCSAFT`.

## Inputs and conventions

All interfaces take vectors in the same component order. Mole fractions
must be finite, nonnegative, and sum to one within `1e-8`; roundoff is
normalized at the public boundary. Zero mole fractions are supported.
Segment number, diameter, energy parameter, and molar mass must be positive.
`kij` must be finite, symmetric, square, and have zero diagonal, within
`1e-12`. Invalid inputs raise `ArgumentError` or `DomainError`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
The explicit exceptions are input `sigma_A` in angstrom and input molar mass
in g/mol. `epsilon_K` denotes epsilon divided by Boltzmann's constant.

Constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Internally, number density is in angstrom⁻³,
using `rho_number = rho_molar * N_A * 1e-30`.

`Z` is the total compressibility factor, including the ideal contribution
of one. The supplied EgiChem displayed compressibility field represents
`Z-1`.

`Ares_J_mol` is residual Helmholtz energy relative to the ideal gas at
the same temperature and density. `Hres_J_mol` is residual enthalpy.
The required `Sres_J_mol_K` is residual entropy relative to the ideal gas
at the same temperature and density. This convention matches the supplied
public caloric values. The additional `Sres_TP_J_mol_K` instead compares
at the same temperature and pressure:

```text
a = Ares/(R*T)
Ures = -R*T²*(∂a/∂T) at fixed density and composition
Hres = Ures + R*T*(Z-1)
Sres(T,rho) = -R*(a + T*(∂a/∂T))
Sres(T,P) = Sres(T,rho) + R*log(Z)
Gres(T,P) = R*T*(a + Z-1 - log(Z))
```

Fugacity coefficients are returned as `lnphi`; exponentiate to obtain
`phi`. Composition derivatives are unconstrained, as required by Appendix
A.33. Internal differentiation includes the explicit mole-fraction
coefficient of each chain contribution.

## Numerical behavior

The hard-sphere Helmholtz expression is rearranged using ratios of segment
moments and `log1p`, avoiding zero-density divisions. Pressure is evaluated
from the analytical hard-chain and dispersion expressions. A small scalar
forward-differentiation implementation supplies temperature and composition
derivatives and the pressure slope.

Density solving locates spinodals, brackets pressure roots on monotonic
intervals, and retains mechanically admissible roots. `"vapor"` selects
the lowest density, `"liquid"` the highest, and `"stable"` selects minimum
Gibbs energy among homogeneous roots at the specified composition.
A single root can serve either requested phase. Stable-root selection
does not establish global stability against mixtures of different
compositions and is not a two-phase flash.

Binary bubble calculations solve pressure equality and both component
chemical-potential equalities with damped Newton iterations, multiple
initial estimates, and a continuation fallback. Accepted solutions must
have positive pressure, distinct positive phase densities, positive
pressure slopes, and the requested liquid/vapor density branches.
Pure compositions use a bracketed pure-fluid Gibbs-energy equality solve.

Check `converged` before using an answer. An unsuccessful state or bubble
calculation returns NaN thermodynamic fields and an explanatory `reason`.
A returned bubble composition is normalized even on failure, but failure
values are not equilibrium results. Absence of VLE and numerical failure
both yield `converged=false`. Extremely close critical states and unusual
parameter combinations may defeat the finite spinodal search or nonlinear
solve.

Fixed-density pressure evaluation calculates the homogeneous EOS directly.
It accepts zero density, rejects packing fractions at or above the
close-packing bound, and may return negative pressure for a mathematical
homogeneous state without asserting stability.

## Verification and delivery note

Run the supplied tests with:

```text
julia --project=. test/runtests.jl
```

The tests cover all 20 supplied density/Z/caloric rows, six fugacity rows,
nine binary bubble rows, pressure and caloric derivative identities,
component permutation, the ideal-gas limit, a pure bubble endpoint, and
invalid inputs. Reference values appear only in tests.

The frozen tool-free attempt permitted no execution. Self-review was
reasoning-based: coefficients, unit conversions, pressure derivatives,
unconstrained composition derivatives, caloric conventions, root selection,
bubble residuals, and failure handling were checked against the packet.
Compilation and numerical test success are therefore unverified.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT` and the three required functions.