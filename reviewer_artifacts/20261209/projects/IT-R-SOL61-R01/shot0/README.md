# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure
fluids and binary mixtures. Only Julia standard libraries are used.

The interoperability manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl`. Load with `julia --project=.` and `using TitanPCSAFT`,
or include the entry file and use `.TitanPCSAFT`.

## Usage

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       masses, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    b.converged && println((b.P_Pa, b.y_vapor))

Pure-fluid calls use length-one vectors and a 1×1 zero interaction matrix.
Parameters are explicit; no database or component-name lookup is performed.
Temperature-dependent interaction parameters must be evaluated by the caller.
Thermodynamic temperature derivatives hold the supplied `kij` fixed.

Inputs use K, Pa, mol/m³, angstrom for segment diameter, K for epsilon/k,
and g/mol for molar mass. State mass density is returned in kg/m³.
Mole fractions must be nonnegative and sum to one within 1e-8.
Segment counts and diameters must be positive; epsilon/k may be zero.
`kij` must be finite, symmetric, and have zero diagonal.

## Thermodynamic conventions

The residual Helmholtz energy is `Ares = R*T*a`, with the ideal gas at the
same temperature, composition, and molar density as reference. The
reported residual entropy uses this same density reference, as in the
supplied public table:

    Z = 1 + rho * (∂a/∂rho)_T,x
    Ures = -R*T² * (∂a/∂T)_rho,x
    Hres = Ures + R*T*(Z - 1)
    Sres = -R * [a + T*(∂a/∂T)_rho,x]

All energies are J/mol and entropy is J/(mol K). Entropy relative to an
ideal gas at the same T,P would additionally contain `R*log(Z)`.

Component residual chemical potentials are differentiated at fixed total
molar density, with composition coordinates treated independently before
applying the mole-fraction constraint. Fugacity coefficients satisfy

    lnphi_i = a + Z - 1 + ∂a/∂x_i - Σ_j x_j*∂a/∂x_j - log(Z).

`Z` is the full compressibility factor. The supplied EgiChem field displays
`Z-1`.

Constants are `R = 8.31446261815324 J/(mol K)`,
`NA = 6.02214076e23 mol⁻¹`, and one angstrom is exactly `1e-10 m`.

## Calculations and failure behavior

The Helmholtz model contains BMCSL hard spheres, the hard-chain correction,
and both Gross–Sadowski dispersion terms with the supplied universal
coefficients. An internal second-order forward differentiator supplies
density, temperature, and composition derivatives.

Density inversion brackets pressure roots between numerically located
spinodals. `"vapor"` selects the lowest mechanically stable density and
`"liquid"` the highest. `"stable"` minimizes homogeneous residual Gibbs
energy across those roots. This compares homogeneous roots at the supplied
composition; it does not perform a mixture flash or tangent-plane test.

Binary bubble calculations solve pressure equality and both fugacity
equalities using damped Newton iteration in logarithmic densities and
vapor-composition logit coordinates. Pure saturation calculations provide
starting estimates when available. A converged solution requires positive
pressure, positive mechanical slopes, normalized vapor composition, and
distinct liquid and vapor densities. Endpoint compositions use pure
saturation.

Invalid inputs raise clear errors. Failed homogeneous inversions raise an
error. Failed bubble calculations return `converged=false` with NaN
pressure and densities; callers must inspect this flag. Fixed-density
pressure calculations can return negative pressure or an unstable density,
with `mechanically_stable` reported separately.

The numerical domain is packing fraction below 0.999. Very near critical
points, coalescing spinodals or nearly identical phases can prevent
convergence. Association, polar terms, solid properties, and ideal-gas
heat-capacity correlations are outside this project's scope.

## Examples and checks

Run `julia --project=. examples/demo.jl` for pure-fluid, mixture, and bubble
examples. Run `julia --project=. test/runtests.jl` for the supplied 20 public
states, pressure round trips, thermodynamic derivative identities,
permutation invariance, hard-sphere and dilute limits, validation errors,
and a binary equilibrium residual check.

This frozen submission was reviewed by reasoning through Julia method
dispatch, units, Helmholtz derivatives, root selection, bubble Jacobians,
and failure paths. Compilation and tests were not executed in the tool-free
delivery environment; the included checks are executable verification
material rather than claimed passing results.

## Provenance

The scientific starting point is Daniel Cordier's supplied Titan Fortran
2008 implementation and its documentation. The equations and coefficients
follow Gross and Sadowski (2001), *Industrial & Engineering Chemistry
Research* 40, 1244–1260, DOI: 10.1021/ie0003887.

This migration consolidates the duplicated density/packing-fraction
kernels, removes implicit parameter databases and global saved state, and
uses constant-density temperature derivatives for residual properties.
The unfinished association routine and the source's empirical
heat-capacity adjustments are not included.

The nitrogen/methane examples use the supplied Titan parameters and
`kij = 0.03`. Propane and n-hexane parameters and the public validation
values come from the supplied frozen packet. Reference values appear only
in tests and do not influence the EOS implementation.