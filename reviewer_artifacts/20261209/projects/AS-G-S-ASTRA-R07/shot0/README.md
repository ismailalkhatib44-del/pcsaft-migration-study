# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. All component parameters are
explicit inputs. The only runtime dependency is Julia's LinearAlgebra
standard library.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and enter:

    using PCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.5, 0.5]
    state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble calculation:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    bubble = bubble_point(300.0, [0.4, 0.6], m, sigma, epsilon, mass, zeros(2, 2))

Check `converged` before using calculated results. Invalid inputs throw clear
argument or dimension errors. Numerical failure returns `converged=false`
and an explanatory `message`.

## Units and conventions

Inputs use K, Pa, mol/m3, segment diameters in angstrom, energy parameters
epsilon/k in K, and molar masses in g/mol. Output energies are J/mol,
entropy is J/(mol K), and optional mass density `rho_kg_m3` is kg/m3.

The constants are R = 8.31446261815324 J/(mol K) and
N_A = 6.02214076e23 mol^-1. Internally, molecular number density is in
angstrom^-3, equal to molar density times N_A times 1e-30.
The implied Boltzmann constant is R/N_A.

`Z` is the full compressibility factor, including its ideal-gas contribution.
`Ares_J_mol` is the residual Helmholtz energy relative to an ideal gas at the
same temperature and density. Residual enthalpy and entropy use the ideal
gas at the same temperature and pressure. With a = Ares/(RT):

- Z = 1 + rho (partial a / partial rho).
- Hres/(RT) = -T (partial a / partial T at fixed rho,x) + Z - 1.
- Sres/R = -T (partial a / partial T at fixed rho,x) - a + log(Z).
- Gres/(RT) = a + Z - 1 - log(Z) = sum(x .* lnphi).

`lnphi` contains natural logarithms of fugacity coefficients.
Component fugacity is x[i] * P * exp(lnphi[i]).

Compositions must be nonnegative and sum to one within 1e-8; rounding within
that tolerance is normalized. Parameters must be finite and positive.
The symmetric interaction matrix must have zero diagonal. Segment numbers
below one are supported, as in the supplied argon parameterization.

## Numerical methods

The implementation evaluates the hard-sphere, chain, and dispersion
Helmholtz terms from Appendix A. Pressure uses their analytic density
derivative. Temperature and unconstrained composition derivatives use
complex-step differentiation of that same Helmholtz expression. This
includes temperature-dependent diameters and the explicit composition
dependence of chain bonding.

Density searches locate spinodals on a combined logarithmic and linear
packing-fraction grid and solve within mechanically stable intervals using
safeguarded Newton iteration. The domain ends just below pi/(3 sqrt(2)).
The vapor and liquid options select the lowest and highest stable density
roots. If only one exists, both select it. The stable option minimizes
homogeneous molar Gibbs energy over the available density roots at the
specified composition; it does not perform a mixture flash or a tangent
plane stability analysis.

Bubble calculations solve pressure equality and both component chemical
potential equalities in logarithmic densities and a composition log ratio.
A deflated residual discourages identical-phase solutions. Multiple initial
estimates are followed by checks on pressure, chemical potentials,
mechanical stability, and density branches. Pure endpoints use a separate
saturation-pressure bracket. A failed search, including absence of a
distinct solution, is reported explicitly.

The scans and multistart searches are finite numerical procedures, not a
proof that every possible root has been found. Extremely narrow critical
regions or pathological parameter sets may return unsuccessful results.
Fixed-density pressure evaluation can return negative pressure or unstable
states because it evaluates the EOS without selecting an equilibrium root.

## Migration decisions

The model follows Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross
Fortran implementation. Full-precision dispersion constants come from
PERTPAR. The reciprocal in C1 includes the correction explicitly identified
in the supplied Fortran comments.

The migration removes COMMON blocks, fixed component storage, file-driven
inputs, the malformed standalone TEST call, and the uninitialized caloric
outputs in PC_SAFT_PROP. All properties are calculated at the final density.
The composition derivative includes the direct derivative of
x[i](1-m[i]) log(g[i,i]), which is present in the Fortran code but omitted
from the printed equation A.35.

The supplied public entropy column is inconsistent with the paper's
thermodynamic identities. For example, the rounded PUB-03 values of Ares,
Hres, Z, and T imply Sres approximately -0.3934 J/(mol K), while the table
lists -0.2367. This implementation uses equations A.46–A.50 consistently;
it does not adjust entropy to reproduce that inconsistent column.

## Self-checks

Run the included checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover invalid inputs, the exact zero-density limit, all 20 public
density/Helmholtz/enthalpy rows, pressure inversion, independent finite
differences of Helmholtz energy, Gibbs and fugacity identities, component
permutation, binary bubble equilibrium, and pure endpoint saturation.

This submission was reviewed by reasoning only under the tool-free
delivery envelope. No Julia compilation, execution, or numerical test
results are claimed. The review checked coefficient ordering, density
conversion, the C1 reciprocal, composition derivatives, caloric reference
states, and rejection of trivial bubble solutions.