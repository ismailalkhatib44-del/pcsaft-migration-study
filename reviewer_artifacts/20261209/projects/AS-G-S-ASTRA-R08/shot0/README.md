# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT model for one or two explicitly parameterized components. No external
packages, databases, executables, or network access are needed.

The interoperability manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, defining module `PCSAFT`.

## Usage

Start Julia with `julia --project=.` and run:

```julia
using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
@assert state.converged
state.rho_mol_m3
state.lnphi

pressure = evaluate_pressure(298.15, state.rho_mol_m3,
                             x, m, sigma, epsilon, kij)
```

Binary bubble-point example:

```julia
bubble = bubble_point(
    300.0, [0.4, 0.6],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.11, 236.77],
    [44.0956, 86.1754], zeros(2, 2)
)
bubble.converged
bubble.P_Pa
bubble.y_vapor
```

Alternatively, `include("src/PCSAFT.jl"); using .PCSAFT` loads the manifest entry
directly.

## Inputs and conventions

Temperature is K, pressure Pa, molar density mol/m³, and molar mass g/mol.
Segment diameter `sigma_A` is in angstrom; `epsilon_K` is epsilon/k in K.
Mass-density output is kg/m³. Energies are J/mol and entropies J/(mol K).

Component vectors must have matching lengths. Mole fractions must be
nonnegative and sum to one within 1e-8; rounding discrepancies within this
tolerance are normalized. Zero component fractions are supported. Parameters
m, sigma, epsilon, and molar mass must be finite and positive. The interaction
matrix must be finite, symmetric, and have zero diagonal.

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant
NA = 6.02214076e23 mol⁻¹, and 1 angstrom = 1e-10 m. Thus the implied Boltzmann
constant is R/NA. Packing fraction is restricted below pi/(3 sqrt(2)).

`Z` is the full compressibility factor, including the ideal contribution of
one. `Ares_J_mol` is the residual Helmholtz energy at the state's temperature
and density. `Hres_J_mol` is residual enthalpy relative to the ideal gas.

**Entropy reference:** the supplied public table's entropy values use the
ideal gas at the same temperature and density. The required
`Sres_J_mol_K` follows that convention:

    Sres/R = -T * (∂a/∂T)rho,x - a,    a = Ares/(R*T).

The paper also specifies residual entropy relative to an ideal gas at the
same temperature and pressure. That value is returned separately as
`Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`.
Consequently, `Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K`.
Fugacity coefficients use the pressure convention:
`sum(x .* lnphi) = Gres_J_mol/(R*T)`.

## Solvers and scientific implementation

The implementation evaluates the hard-chain and dispersion Helmholtz
expressions in Gross and Sadowski, Industrial & Engineering Chemistry
Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, using the supplied
Fortran coefficient precision.

Density derivatives are propagated algebraically through the Helmholtz
expression with an internal second-order scalar derivative type.
Temperature and unconstrained composition derivatives use complex-step
differentiation of that same expression. Temperature derivatives hold
molar density fixed. Composition derivatives include the direct chain
coefficient derivative as well as the contact-value derivative.

Pressure roots are bracketed between isotherm turning points and refined
with safeguarded Newton iteration. Only mechanically stable roots are
accepted. `"vapor"` chooses the lowest-density root, `"liquid"` the highest,
and `"stable"` the minimum molar Gibbs energy among those roots. If there
is one root, all three selections return it. This is homogeneous density-root
selection, not a global mixture stability or flash calculation.

Bubble calculations solve both component fugacity equalities in log pressure
and vapor composition ratio. EOS-derived pure saturation calculations and
liquid fugacities supply initial estimates. Both phases use mechanically
stable density roots. Homogeneous solutions are excluded. Pure composition
endpoints use pure-component saturation.

Invalid inputs throw descriptive errors. Numerical failures return
`converged=false` and a message. A successful fixed-density evaluation may
have negative pressure or negative pressure slope; these are legitimate
evaluations of an unstable isotherm, not accepted homogeneous pressure roots.
Bubble convergence is not guaranteed for every parameter set, very close
to criticality, or in systems with competing liquid-liquid equilibria.
The solver reports failure rather than labeling an unresolved state valid.

## Migration review and validation

The implementation corrects the missing inverse in printed equation A.11
and derives all properties from one Helmholtz expression. It does not retain
the source's COMMON blocks, uninitialized caloric outputs, component limit,
interactive driver, or unconstrained density Newton loop.

The hard-sphere expression is rearranged to remain analytic at zero density.
Fugacity derivatives include the explicit derivative of
`-sum(x[i]*(m[i]-1)*log(g[i,i]))`, which is absent from printed A.35 but
present in the supplied Fortran calculation.

`test/runtests.jl` includes all 20 rounded public reference states,
thermodynamic identities, independent finite-difference checks, component
permutation and identical-component checks, pure endpoints, invalid-input
checks, and binary bubble pressure/fugacity consistency. Reference values
are confined to tests and are never used by the model.

Run the tests with:

    julia --project=. test/runtests.jl

This submission received a reasoning-based review of equations, units,
derivatives, entropy references, root selection, and Julia interfaces.
No compilation or numerical tests were executed in the frozen tool-free
attempt; the included tests are provided for execution after submission.