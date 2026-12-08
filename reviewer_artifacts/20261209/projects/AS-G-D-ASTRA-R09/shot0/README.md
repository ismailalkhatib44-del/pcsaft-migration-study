# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one-
and two-component systems. Only Julia standard libraries are used.
The thermodynamic implementation uses explicit component parameters;
component names and public reference values appear only in the tests.

The interoperability manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Loading and examples

Use Julia 1.9 or later. From the project directory:

    julia --project=.

Then:

    using PCSAFT

Alternatively, without package loading:

    include("src/PCSAFT.jl")
    using .PCSAFT

Pure methane at 298.15 K and 1 MPa:

    s = evaluate_state(
        298.15, 1.0e6,
        [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable"
    )
    s.converged
    s.rho_mol_m3
    s.lnphi

Pressure at a specified molar density:

    p = evaluate_pressure(
        298.15, 1000.0,
        [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
    )

Binary propane/hexane bubble point:

    b = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.11, 236.77],
        [44.0956, 86.1754],
        zeros(2, 2)
    )
    b.converged
    b.P_Pa
    b.y_vapor

Always inspect `converged` before using numerical results. A failed
calculation returns NaN result fields and a descriptive `message`.

## Inputs and outputs

The function signatures, in order, are:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                      epsilon_K, kij)

    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Temperature is in K, pressure in Pa, and molar density in mol/m3.
Segment number `m` is dimensionless. Segment diameter `sigma_A` is
in angstroms, and `epsilon_K` is epsilon/k in K. The explicitly named
molar-mass input is in g/mol; mass-density output is in kg/m3.

All component vectors share the same ordering. Compositions must be
nonnegative and sum to one within 1e-8; deviations within that tolerance
are normalized. `kij` must be finite, symmetric, and have a zero
diagonal, within numerical tolerance. Positive segment numbers below
one are allowed. Component vectors must have length one or two.
The bubble interface requires a binary parameter set and accepts its
pure-composition endpoints.

Homogeneous-state results contain:

- `rho_mol_m3`, `rho_mass_kg_m3`, and total `Z`.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `Sres_P_J_mol_K` and `Gres_J_mol`.
- A component vector `lnphi`.
- `eta`, `P_calculated_Pa`, `converged`, and `message`.

Fugacity coefficients can be obtained with `exp.(s.lnphi)`. Logarithms
are returned directly to avoid unnecessary exponential overflow.

Fixed-density results contain `P_Pa`, `Z`, `Ares_J_mol`, `converged`,
and `message`. Zero density returns P = 0, Z = 1, and Ares = 0.
This interface evaluates the EOS directly; negative pressure or a
mechanically unstable state at a specified density is not a density
solver failure.

Bubble results contain `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.

Invalid inputs raise `ArgumentError` or `DomainError`. State pressures
and temperatures must be strictly positive. Density must be
nonnegative and below the supported close-packing limit.

## Thermodynamic conventions

The kernel calculates the dimensionless molar residual Helmholtz energy

    a = Ares / (R*T)

relative to the ideal gas at the same temperature, density, and
composition. Pressure satisfies

    Z = 1 + rho * (da/drho)
    P = rho_mol_m3 * R * T

with the second line multiplied by Z in the actual EOS:
P = Z * rho_mol_m3 * R * T.

The public reference column labelled compressibility factor is Z - 1.
The interfaces return total Z.

The supplied public entropy numbers use the same-temperature,
same-density ideal-gas reference:

    Sres_J_mol_K = R * (-T * da/dT - a)

The temperature derivative holds molecular density and composition
fixed. Appendix A.48 instead uses the same-temperature, same-pressure
reference, exposed separately:

    Sres_P_J_mol_K = Sres_J_mol_K + R * log(Z)

Consequently,

    Hres_J_mol = R*T * (-T * da/dT + Z - 1)
    Gres_J_mol = R*T * (a + Z - 1 - log(Z))
    Gres_J_mol = Hres_J_mol - T*Sres_P_J_mol_K

The corresponding fugacity identity is

    sum(x .* lnphi) = Gres_J_mol / (R*T)

This distinction is necessary to reproduce the supplied public entropy
values while retaining the pressure-reference convention of the paper.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant
6.02214076e23 mol^-1, and Julia's mathematical pi. The implied
Boltzmann constant is R/Avogadro's constant. Internally, molecular
number density is in angstrom^-3:

    r = rho_mol_m3 * 6.02214076e23 * 1e-30

## Numerical approach and scope

A shared Helmholtz kernel implements the hard-sphere, chain, and
first- and second-order dispersion contributions. It uses the supplied
Fortran's full-precision universal coefficients and Lorentz-Berthelot
combining rules. The reciprocal missing from printed A.11 is restored.
Composition differentiation includes the direct chain contribution
missing from printed A.35.

An internal directional second-order differentiation type evaluates
density, temperature, and unconstrained composition derivatives.
Composition derivatives do not renormalize perturbed mole fractions.
Low-density algebra and log1p avoid removable zero-density
singularities.

Density inversion first locates pressure extrema on a combined
logarithmic and linear packing-fraction grid, with additional
refinement of shallow derivative minima. Mechanically stable branches
are inverted using safeguarded Newton and bisection iterations.
The upper packing fraction is pi/(3*sqrt(2)), reduced slightly to keep
the numerical boundary open.

`"vapor"` selects the lowest mechanically stable density root;
`"liquid"` selects the highest. If only one root exists, both select it.
`"stable"` minimizes molar Gibbs energy over the available mechanically
stable homogeneous roots at the specified composition. It does not
perform a composition-stability analysis or a multiphase flash.

The bubble solver uses pure-component saturation estimates where
available, multiple deterministic starting points, and damped
iterations in log pressure and vapor-composition logit. Both component
fugacities must agree. Pure endpoints use equality of pure-fluid Gibbs
energies. Identical-phase roots are excluded.

All searches have finite iteration limits. There is no guarantee of
finding every coexistence solution, particularly extremely close to a
critical point, at extreme parameter scales, or where several distinct
mixture equilibria compete. A bubble solution requires a liquid-vapor
packing-fraction separation exceeding 1e-7. Failure is reported rather
than represented as a converged equilibrium. No association, explicit
polar term, general LLE solver, or general flash calculation is included.

## Tests and provenance

Run:

    julia --project=. test/runtests.jl

Or:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests contain the 20 supplied public reference rows, with
tolerances allowing displayed rounding and small constant differences.
They also check pressure round trips, zero-density and dilute limits,
finite-difference density and temperature derivatives, chemical
potentials from mole-amount derivatives, component permutation,
thermodynamic identities, input errors, binary bubble fugacity
equality, and a pure-component saturation endpoint.

Scientific sources are the supplied `PC_SAFT_PROP.f` and Gross and
Sadowski, Industrial & Engineering Chemistry Research 2001, 40,
1244-1260, DOI 10.1021/ie0003887, especially Appendix A. Public fixtures
are the supplied frozen EgiChem reference table and component/binary
parameter files.

Finalization note: the manifest is `submission.toml`, and the entry
file is `src/PCSAFT.jl`. Self-review checked equations, derivative
conventions, units, interfaces, and failure handling by reasoning.
No compilation or numerical tests were performed during the
tool-free preparation; the included tests are executable checks,
not claimed passing results.