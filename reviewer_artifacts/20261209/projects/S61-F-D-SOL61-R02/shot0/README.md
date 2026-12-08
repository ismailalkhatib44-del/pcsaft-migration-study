# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT model in
Gross and Sadowski (2001), using the supplied paper, equation images, public
reference rows, and frozen interface contract. Only Julia standard libraries
are used. Parameters are explicit; the implementation contains no compound
database or reference-case detection.

The interoperability manifest is `submission.toml`. Its entry file is
`src/PCSAFT.jl`, module `PCSAFT`.

## Usage

From the project directory:

    using PCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    state.converged || error(state.message)
    state.rho_mol_m3
    state.lnphi

    pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble-point example:

    xL = [0.4, 0.6]
    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    bubble = bubble_point(330.0, xL, m, sigma, epsilon, mass, zeros(2, 2))
    bubble.converged || error(bubble.message)
    bubble.P_Pa
    bubble.y_vapor

Alternatively, load the entry directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Inputs and outputs

All component vectors share component order. One or two components are
supported. Mole fractions must be finite, nonnegative, and sum to one within
1e-8; rounding within that tolerance is normalized. Segment numbers,
diameters, energies, and molar masses must be finite and positive. Segment
numbers below one are supported. The interaction matrix must be finite,
symmetric, and have zero diagonal. Temperature and specified pressure must
be positive.

Units:

- Temperature: K.
- Pressure: Pa.
- Molar density: mol/m3.
- Molar mass input: g/mol.
- Segment diameter input `sigma_A`: angstrom.
- Segment energy input `epsilon_K`: epsilon/k in K.
- Energies: J/mol.
- Entropy: J/(mol K).
- Additional mass density: kg/m3.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs are actual
`P_Pa`, `rho_mass_kg_m3`, `Sres_P_J_mol_K`, `Gres_J_mol`, and `message`.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and
`message`. Zero density returns P=0, Z=1, and Ares=0. A negative algebraic EOS
pressure does not itself make a fixed-density evaluation unsuccessful.

`bubble_point` returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.
One-component saturation and pure binary endpoints are also supported.

Always inspect `converged` before using numerical results. Unsuccessful
iterative calculations return false and NaN results. Invalid input raises
an argument or domain error. Fixed-density inputs at or above closest
packing raise a domain error.

## Thermodynamic conventions

The dimensionless residual Helmholtz energy is a=Ares/(RT). The implementation
uses

    Z = 1 + rho * (da/drho) at fixed T and composition
    Ares = R*T*a
    Hres = R*T*(-T*da/dT + Z - 1)
    Sres_V = -R*(a + T*da/dT)
    Sres_P = Sres_V + R*log(Z)
    Gres_P = R*T*(a + Z - 1 - log(Z))

The required `Sres_J_mol_K` is Sres_V, matching the supplied public reference
rows. For example, PUB-04 implies approximately -2.722 J/(mol K) under this
convention. The pressure-reference residual entropy from Appendix A.48 is
returned separately as `Sres_P_J_mol_K`.

The returned `Z` is the full compressibility factor. The supplied EgiChem
displayed field is Z-1.

Fugacity coefficients use Appendix A.32-A.33. Composition derivatives hold
other component fractions independent, without normalization inside the
differentiated kernel. Differentiating the original Helmholtz expression
also includes the direct chain term omitted from the printed A.35.
The C1 density derivative includes its required negative sign.

Constants are R=8.31446261815324 J/(mol K) and exact
N_A=6.02214076e23 mol^-1. Internally, number density is
rho_mol_m3*N_A*1e-30 in angstrom^-3. These constants replace the rounded
Avogadro value printed in the paper.

## Numerical behavior

The kernel uses moment ratios and a low-density series to avoid singular
zero-density expressions. Table 1 polynomials use Horner evaluation.
Temperature and composition derivatives use an internal forward
differentiation type. The analytical compressibility expression is also
differentiated to locate pressure extrema.

Density searches sample the physical packing interval, insert detected
extrema, refine pressure brackets, and check pressure residuals and positive
mechanical slope. `"vapor"` chooses the lowest-density admissible root;
`"liquid"` chooses the highest. A single admissible root can serve either
request. `"stable"` chooses the minimum-Gibbs homogeneous root at the given
composition. It does not perform a mixture stability analysis or flash.

Binary coexistence solves common pressure and both chemical-potential
equalities using logarithmic densities and a bounded vapor composition.
Finite differences construct the Newton Jacobian of these coexistence
residuals; the underlying thermodynamic derivatives use forward
differentiation. Damping, regularized fallback steps, and multiple initial
guesses are included. Pure saturation additionally uses a Gibbs crossing
between spinodal pressures.

Accepted coexistence results have positive common pressure, matching
fugacities, positive mechanical slopes, and matching outer density branches.
The vapor and liquid densities must differ by more than 1e-4 relatively.
Critical or otherwise unresolved coexistence can therefore return false.
Finite searches and Float64 arithmetic do not guarantee convergence for
every possible parameter set. Association, polar terms, solid phases, and
ideal-gas caloric contributions are outside scope.

## Self-checks and finalization record

Run:

    julia --project=. test/runtests.jl

or:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests include all 20 supplied public states, allowances for displayed
rounding, pressure/state consistency, the pure hard-sphere reduction,
dilute limits, component permutation, finite-difference thermodynamic
identities, composition chemical potentials, invalid inputs, pure
saturation, and binary fugacity equality. Public fixture data is used only
by tests.

Final reasoning checks covered units, manifest/interface agreement,
coefficient transcription, derivative signs, entropy conventions, and
failure outputs. This delivery was developed under the tool-free envelope:
no compilation or numerical tests were executed before freezing.