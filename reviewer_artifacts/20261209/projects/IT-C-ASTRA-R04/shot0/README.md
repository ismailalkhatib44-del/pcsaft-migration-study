# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids
and binary mixtures. Component parameters are explicit; no database, network
access, external executable, or nonstandard package is required.

The interoperability manifest is `submission.toml`. Its entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Run from this directory with Julia 1.9 or newer:

    julia --project=. examples/titan.jl
    julia --project=. test/runtests.jl

Alternatively, load with `using TitanPCSAFT`, or include the entry file and use
`.TitanPCSAFT`.

## Interfaces

    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

All functions return named tuples. The state function returns molar and mass
density, Z, residual Helmholtz energy, residual enthalpy, residual entropy,
natural logarithms of fugacity coefficients, and `converged`. Pressure and
bubble outputs follow the manifest contract.

Inputs use kelvin, pascal, and mol/m3. Segment diameter is in angstrom and
the explicitly named molar-mass input is in g/mol; returned mass density is
kg/m3. Energies are J/mol and entropy is J/(mol K). Segment count and kij are
dimensionless. Arrays must share component order. Mole fractions must be
nonnegative and sum to one within 1e-8; accepted roundoff is normalized.
Interaction matrices must be symmetric with zero diagonal.

For example, the supplied N2/CH4 fixture is:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2e6, [0.5, 0.5],
                       m, sigma, epsilon, masses, kij, "stable")
    b = bubble_point(110.0, [0.2, 0.8],
                     m, sigma, epsilon, masses, kij)

Inspect `b.converged` before using bubble outputs.

## Scientific conventions

The implementation follows the hard-chain and dispersion equations and
universal coefficients in the supplied Titan source, attributed there to
Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001),
1244–1260. Association and polar terms are excluded.

Mixing uses arithmetic segment diameters and
epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k) * (1-kij).
The provided kij is constant during temperature derivatives.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant
6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. Molecular density inside the
kernel is molecules/angstrom3. Pressure uses the specified R consistently.

Let a = Ares/(RT), rho be molar density, and a_T denote the derivative at
fixed rho and composition. Returned properties satisfy:

    Z = 1 + rho * (partial a / partial rho)
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*a_T)
    Sres = -R*(a + T*a_T)
    mu_res_i/(RT) = a + Z - 1 + a_xi - sum(x_j*a_xj)
    lnphi_i = mu_res_i/(RT) - log(Z)

Ares and Sres refer to an ideal gas at the same temperature and density.
This entropy convention matches the supplied public reference values.
Entropy departure relative to an ideal gas at the same T and P is instead
`Sres_J_mol_K + R*log(Z)`. Hres requires no such density-reference correction.
The reported Z is the full compressibility factor; the public display's
Z-minus-one convention is not used for the output.

Temperature and independent composition derivatives use complex-step
differentiation of the shared analytic Helmholtz kernel. Pressure and Z use
analytic expressions. In particular, thermal derivatives hold density fixed,
and chemical-potential derivatives hold molecular density fixed before the
composition correction. They do not differentiate a pressure-root solve.

## Phase selection and numerical behavior

`"vapor"` selects the lowest mechanically stable density root; `"liquid"`
selects the highest. Both may return a metastable homogeneous state. They
return the same result if only one root exists. `"stable"` minimizes molar
Gibbs energy among mechanically stable homogeneous roots at the specified
composition. It does not perform a two-phase flash or a global mixture
stability analysis.

Density inversion locates pressure extrema and bisects the resulting
branches. Its search domain is packing fraction zero to 1-1e-8. An extremely
narrow pair of extrema near a critical point can remain unresolved by the
finite scan. Missing roots or numerical failures raise `ConvergenceError`.

Bubble calculations solve pressure equality and component chemical-potential
equality with damped Newton iteration in logarithmic density and composition
coordinates. EOS-based initialization and multiple starting points are used.
A candidate must have distinct densities, positive pressure, positive
isothermal pressure slopes, the intended liquid/vapor density branches, and
matching fugacities. Pure endpoints are reduced to pure saturation and absent
components are restored as exact zeros. One-component saturation calls are
also accepted.

Bubble failure returns `converged=false`, a diagnostic message, and NaN
numerical fields. Such failure can indicate absence of a distinct coexistence
state or numerical nonconvergence; it is not a proof of phase stability.
No method here guarantees discovery of every equilibrium for arbitrary
interaction parameters or states arbitrarily close to criticality.

Fixed-density pressure evaluations allow zero density and negative-pressure
homogeneous states. They impose the EOS packing-fraction domain but do not
assert stability. Other invalid inputs raise clear argument or domain errors.

## Migration and self-review

The implementation consolidates the duplicate density/packing-fraction
kernels, removes database and saved-state dependence, and replaces process
termination with exceptions or an explicit failure result. It preserves the
source's chain contribution, including its composition derivative through
the complete Helmholtz expression. It corrects the legacy constant-pressure
thermal differentiation and uses composition-weighted molar mass.

The supplied console-formatting library, database reader, unfinished
association routine, empirical heat-capacity adjustments, solid-property
tables, and Fortran build scripts are outside this project's specified
non-associating interface.

A reasoning-based review checked coefficient transcription, angstrom/SI
conversion, the pure hard-sphere limit, the zero-density limit, chemical
potential differentiation, entropy reference convention, phase-root
selection, and bubble residual definitions.

The included tests cover all 20 supplied public reference states, independent
finite-difference thermodynamic identities, component-order invariance,
pressure round trips, binary bubble fugacity equality, pure endpoints, and
input validation. These tests were prepared but not executed: the frozen
delivery envelope prohibited compilation and tool use before submission.