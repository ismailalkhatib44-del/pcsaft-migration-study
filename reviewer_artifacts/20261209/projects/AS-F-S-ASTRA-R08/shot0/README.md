# PCSAFTFrozen

Self-contained, non-associating PC-SAFT for one- and two-component systems.
Only Julia standard libraries are required. Runtime calculations use explicit
parameters and do not consult component names or reference tables.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFTFrozen.jl`, defining module `PCSAFTFrozen`. Julia 1.9 or newer is
supported.

## Usage

Start Julia with this directory as its active project:

    julia --project=.

Then evaluate a methane/propane mixture:

    using PCSAFTFrozen

    x = [0.4, 0.6]
    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    s = evaluate_state(360.0, 4.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    @assert s.converged
    s.rho_mol_m3, s.Z, s.lnphi

    p = evaluate_pressure(360.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble calculation for propane/hexane:

    b = bubble_point(300.0, [0.5, 0.5],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2, 2))
    @assert b.converged
    b.P_Pa, b.y_vapor

The manifest also supports direct inclusion without package installation:

    include("src/PCSAFTFrozen.jl")
    using .PCSAFTFrozen

## Inputs and outputs

Temperature is in K, pressure in Pa, molar density in mol/m3, and returned
mass density in kg/m3. Energies are in J/mol and entropy in J/(mol K).
The parameter interfaces explicitly take `sigma_A` in angstrom,
`epsilon_K = epsilon/k` in K, and `molar_mass_g_mol` in g/mol.

`m`, sigma, epsilon and molar mass must be finite and positive. Segment
numbers below one are supported. Mole fractions must be finite, nonnegative,
and sum to one within 1e-8; only roundoff within this tolerance is normalized.
The finite interaction matrix must be symmetric with zero diagonal.
Invalid inputs raise clear errors.

`evaluate_pressure` returns `P_Pa`, full `Z`, `Ares_J_mol`, and `converged`.
It accepts zero density and evaluates unstable states as well as stable
ones. Densities at or above the close-packing limit are rejected.

`evaluate_state` returns all contract fields, logarithmic fugacity
coefficients `lnphi`, mass density, and diagnostic fields. `"vapor"` selects
the lowest mechanically stable density root; `"liquid"` selects the highest.
`"stable"` minimizes molar Gibbs energy among the resolved homogeneous roots
at the supplied composition. A single root is returned for either phase
request when only one exists.

`bubble_point` requires two components. It returns pressure, normalized vapor
composition, both molar densities, and `converged`. Zero mole-fraction
endpoints use pure-component saturation. Interior solutions must pass
pressure equality, both chemical-potential equalities, positive mechanical
slopes, and outer density-branch checks. Equal-density trivial solutions are
excluded. Failed searches return `converged=false`, NaN result fields and
an explanatory message.

Always check `converged` before using results.

## Thermodynamic conventions

The implementation uses the supplied Gross and Sadowski (2001) Table 1 and
Appendix A Helmholtz formulation, with Lorentz-Berthelot mixing and constant
input kij. There are no association or polar contributions.

Constants are:

- R = 8.31446261815324 J/(mol K), as required.
- N_A = 6.02214076e23 mol^-1, the exact SI Avogadro constant.
- k = R/N_A = 1.380649e-23 J/K.
- Number density in angstrom^-3 = molar density times N_A times 1e-30.
- Maximum packing fraction = pi/(3 sqrt(2)).

Writing a = Ares/(RT), the outputs use:

- Ares = RT a.
- Z = 1 + rho times the density derivative of a.
- Hres = RT[-T a_T + Z - 1], with a_T at fixed density and composition.
- lnphi_i = mu_res_i/(RT) - ln(Z).

There is a reference-state distinction in the supplied materials. The public
entropy values correspond to the ideal gas at the same T and density:

    Sres_J_mol_K = -R (a + T a_T)

For example, this convention reproduces the public entropy through
(Hres - Ares)/T - R(Z - 1). Therefore the required entropy field follows the
public table. The additional field `Sres_PT_J_mol_K` supplies the Appendix A.48
departure from the ideal gas at the same T and P:

    Sres_PT_J_mol_K = Sres_J_mol_K + R ln(Z)

`Gres_J_mol` uses the same-T,P convention, RT[a + Z - 1 - ln(Z)].
The public field described as a compressibility factor is Z-1; this project's
`Z` always includes the ideal contribution.

## Numerical implementation and limits

Pressure uses explicit analytical density derivatives. Temperature and
unconstrained composition derivatives use complex-step differentiation of
the Helmholtz kernel, followed by the composition projection in A.33.
Differentiating A.4 directly retains the explicit chain-weight derivative
-(m_k - 1) ln(g_kk), which is missing from the printed A.35 expression.
The hard-sphere contact function uses the squared denominator in A.7.

A density-independent moment rearrangement removes the apparent zero-density
singularities in A.6. `log1p` preserves dilute-limit accuracy.

Density searches locate spinodals on a combined logarithmic and linear
packing-fraction grid and solve within increasing-pressure intervals using
safeguarded Newton iteration. Binary bubble calculations solve for both
densities and vapor composition with damped Newton iteration and multiple
parameter-based initializations. Pure saturation estimates are initial
guesses only.

This is a Float64 numerical solver, not a proof that all roots exist or have
been enumerated. Very narrow near-critical loops, extreme parameters,
very small saturation pressures, and multiple or retrograde bubble solutions
can remain unresolved. Bubble calculations return the first separated
solution that passes the stated checks. The code does not perform a global
mixture tangent-plane stability analysis or a multiphase flash; `"stable"`
means stable among homogeneous density roots at the fixed input composition.

## Validation and delivery note

Run the included tests with:

    julia --project=. test/runtests.jl

Alternatively use the standard package test target:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests contain all 20 supplied public reference states with tolerances for
their displayed rounding, zero-density and invalid-input checks, independent
finite-difference thermodynamic identities, extensive Helmholtz chemical
potential checks, component permutation invariance, and vapor-liquid
equilibrium closure.

This submission was reviewed by reasoning only under the tool-free delivery
restriction. No compilation or tests were executed. The review covered
coefficient transcription, SI conversion, the dilute limit, pressure
derivatives, composition projection, the public entropy convention, density
branch selection, and rejection of trivial bubble solutions.