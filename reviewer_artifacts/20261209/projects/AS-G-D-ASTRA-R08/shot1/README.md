# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or
two components, based on the supplied Gross and Sadowski (2001) paper and
Fortran source. Only Julia standard libraries are used. Parameters are
explicit; association and explicit polar interactions are outside scope.

The manifest is `submission.toml`; its entry file is `src/PCSAFT.jl`,
module `PCSAFT`.

## Repair and entropy convention

The disclosed failures concern the entropy reference state. Their
differences agree, within the displayed reference precision, with
`-R*log(Z)`. The supplied public entropy column uses the ideal gas at
the same temperature and density. The prior artifact returned entropy
relative to the ideal gas at the same temperature and pressure.

Equation A.47 explicitly relates these two definitions. The required
`Sres_J_mol_K` now reports the same-temperature, same-density quantity.
The additional `Sres_TP_J_mol_K` retains the same-temperature,
same-pressure quantity. The underlying Helmholtz function, derivatives,
enthalpy, pressure, fugacity, density selection, and equilibrium algorithms
are unchanged. This is a general reference-state conversion with no fitted
correction or case lookup.

## Loading and usage

With Julia 1.9 or later, from the project directory:

    julia --project=. examples/basic.jl

Alternatively:

    include("src/PCSAFT.jl")
    using .PCSAFT

Example parameters and calls:

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)
    x = [0.4, 0.6]

    p = evaluate_pressure(300.0, 100.0, x, m, sigma, epsilon, kij)
    s = evaluate_state(300.0, 1e6, x, m, sigma, epsilon, mass, kij, "vapor")

    b = bubble_point(300.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2))

Check `b.converged` before using bubble results. On failure, its required
numeric fields contain NaN and `message` describes the failure.

## Inputs and outputs

Inputs use K, Pa, and mol/m3. Segment diameter `sigma_A` is in angstrom;
`epsilon_K` denotes epsilon divided by Boltzmann's constant, in K.
Molar masses are in g/mol as specified by the interface.

Component vectors share the same ordering. Compositions must be
nonnegative and sum to one; sums within 1e-8 of one are normalized.
Internal composition derivatives are never normalized.

Segment numbers, diameters, and molar masses must be positive.
Segment energies must be nonnegative; zero permits a hard-chain limit.
Finite symmetric interaction matrices with zero diagonal are accepted.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`,
`eta`, and `mechanically_stable`. Zero density gives the ideal-gas limit.
A fixed-density evaluation may return negative pressure or mechanical
instability as mathematical EOS values.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include
`Sres_TP_J_mol_K`, `Gres_J_mol`, `rho_mass_kg_m3`, packing fraction,
calculated pressure, target pressure, and phase.

`"vapor"` selects the lowest-density mechanically stable root,
`"liquid"` the highest, and `"stable"` the root with minimum molar Gibbs
energy at the supplied composition. With one stable root, all choices
select it. This is homogeneous root selection, not a mixture flash.

`bubble_point` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.
One-component inputs and exactly pure binary endpoints use pure-fluid
saturation. Interior binary compositions use a multistart coexistence
solve. Successful results have distinct phases, positive mechanical
slopes, and matching pressures and component fugacities. A sampled
tangent-plane check rejects readily detectable competing phases; it
is not an exhaustive global stability proof.

Invalid inputs throw `ArgumentError`. Failed homogeneous calculations
throw a clear numerical error. Failed bubble calculations return
`converged=false`.

## Thermodynamic definitions

Constants:

- R = 8.31446261815324 J/(mol K).
- Avogadro's constant = 6.02214076e23 mol^-1.
- Boltzmann's constant is implicitly R divided by Avogadro's constant.
- 1 angstrom = 1e-10 m.

Internal molecular density is in angstrom^-3. Packing fraction is

    eta = (pi/6) * rho_number * sum(x_i * m_i * d_i^3)

and is restricted below pi/(3 sqrt(2)), with a small numerical margin.

A shared reduced residual Helmholtz function `a = Ares/(R*T)` determines
all properties. First and second derivatives are propagated by exact chain
rules up to floating-point roundoff. Temperature derivatives hold molecular
density and composition fixed:

    Z = 1 + rho * da/drho
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)

    Sres_J_mol_K = R*(-T*da/dT - a)
    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)

    Gres = R*T*(a + Z - 1 - log(Z))

Thus `Sres_J_mol_K = -(d Ares/dT)_(rho,x)` uses the ideal gas at the same
temperature, density, and composition. The TP entropy uses the ideal gas
at the same temperature, pressure, and composition, as in A.47-A.48.
The two corresponding consistency checks are

    Hres - T*Sres_J_mol_K = Ares + R*T*(Z - 1)
    Hres - T*Sres_TP_J_mol_K = Gres

Independent composition derivatives at fixed temperature and density give

    lnphi_i = a + Z - 1 - log(Z) + da/dx_i - sum(x_j*da/dx_j)

and `Gres/(R*T) = sum(x_i*lnphi_i)`.
Absent components are allowed, including limiting fugacity coefficients.

## Source reconciliation

Equations and coefficients derive from the supplied `PC_SAFT_PROP.f`
and Gross and Sadowski, Industrial & Engineering Chemistry Research 40
(2001), 1244-1260, DOI 10.1021/ie0003887.

Full-precision Fortran coefficients are retained. The explicit multipliers
on the `bp` rows are applied exactly once. The reciprocal missing from the
printed right-hand side of A.11 is included, as documented in the Fortran.
The contact expression follows A.7, including its squared middle
denominator. Differentiation of the complete chain Helmholtz expression
includes the direct composition-prefactor derivative omitted from A.35.
Derivatives follow the Helmholtz function rather than inconsistent
printed derivative expressions.

COMMON blocks, implicit typing, stale final-density quantities,
uninitialized caloric outputs, and the driver's early TEST diversion
are not retained. Examples use explicit parameters from the supplied
parameter table.

## Numerical methods and limits

Mechanically stable isotherm intervals are identified using logarithmic
and linear density samples and refinement of local derivative minima.
Density roots use bracketed Newton iterations.

The bubble solver uses logarithmic packing fractions and vapor composition
odds, damped Newton/regularized least-squares steps, and multiple seeds.
Finite differences are used only for its small nonlinear-solver Jacobian.

Calculations use Float64 and bounded searches. Unresolved critical points,
nearly coincident phases, extreme parameters, pressures below dense-phase
cancellation resolution, or failure to find a bubble root are reported as
unsuccessful. A finite search cannot guarantee discovery of every root.
The bubble solver returns its first verified solution.

## Validation

Run self-checks:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover derivative arithmetic, input validation, dilute and zero-density
limits, pressure/Helmholtz consistency, temperature and composition
derivatives, both entropy references, Gibbs/fugacity identities, component
permutation, pure limits, density round trips, and pure and binary
coexistence.

Compare the 20 supplied public rows:

    julia --project=. examples/public_check.jl

The comparison uses the public entropy column as the same-density
quantity. Its Gibbs identity diagnostic first converts that column to
the TP reference using A.47. Public data are validation fixtures only;
the EOS never reads them. The displayed public compressibility field
was Z-1, and the fixture uses the supplied derived Z.

The repair was reviewed algebraically against the packet and disclosed
failure report. No tools, compilation, or numerical tests were run during
this repair. The manifest, complete entry file, and executable self-checks
are included; successful execution of the repaired project is not claimed.