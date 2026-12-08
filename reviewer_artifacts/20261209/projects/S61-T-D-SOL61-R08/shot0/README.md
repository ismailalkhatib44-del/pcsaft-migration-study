# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or
two components. Production calculations use explicit component parameters and
the universal Gross–Sadowski coefficients. They do not access component
databases, public reference rows, external programs, or network services.

Julia 1.6 or later is required. The production module uses Base only; the
included tests use the standard libraries Test and TOML.

## Load and use

From the project directory, start `julia --project=.` and run:

```julia
using TitanPCSAFT

# Component order: N2, CH4
x = [0.2, 0.8]
m = [1.2414, 1.0000]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    90.0, 1.5e5, x, m, sigma_A, epsilon_K, mass_g_mol, kij, "liquid"
)

if s.converged
    p = evaluate_pressure(
        90.0, s.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
    )
end

b = bubble_point(110.0, x, m, sigma_A, epsilon_K, mass_g_mol, kij)
```

A pure fluid uses vectors of length one and a `zeros(1,1)` interaction matrix.
For example:

```julia
s = evaluate_state(
    298.15, 1.0e6, [1.0], [1.0], [3.7039], [150.030],
    [16.0425], zeros(1,1), "stable"
)
```

Run the supplied example with `julia --project=. examples/titan.jl`.
Run self-tests with `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Interfaces and units

All component vectors share the same order. Composition must be nonnegative
and sum to one within 1e-10; accepted rounding discrepancies are normalized.
Segment numbers and diameters must be positive, energies nonnegative, and
molar masses positive. `kij` must be finite and symmetric with zero diagonal.
Invalid inputs raise `ArgumentError`.

The three discovery names are defined in `submission.toml`.

| Function | Inputs | Required outputs |
|---|---|---|
| `evaluate_state` | T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase | rho_mol_m3, Z, Ares_J_mol, Hres_J_mol, Sres_J_mol_K, lnphi, converged |
| `evaluate_pressure` | T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij | P_Pa, Z, Ares_J_mol, converged |
| `bubble_point` | T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij | P_Pa, y_vapor, rho_liquid_mol_m3, rho_vapor_mol_m3, converged |

Temperature is K, pressure Pa, molar density mol/m³, energy J/mol, and entropy
J/(mol K). `sigma_A` is in angstrom and `epsilon_K` is epsilon/k_B in kelvin.
The contracted molar-mass input is g/mol; it is converted to kg/mol for the
additional `rho_mass_kg_m3` output.

State results also include residual chemical potentials divided by RT,
packing fraction, calculated pressure, pressure residual, available stable
density roots, and the same-pressure residual entropy.

The constants are:

- R = 8.31446261815324 J/(mol K).
- N_A = 6.02214076e23 mol^-1.
- One angstrom = 1e-10 m.
- k_B = R/N_A, consistently derived from the specified gas constant.

Only hard-chain and dispersion terms are included. Association, polar
contributions, solid properties, and ideal-gas heat-capacity correlations are
outside the frozen contract.

## Thermodynamic conventions

The kernel evaluates `a = Ares/(RT)`. Derivatives yield:

```text
Z = 1 + rho * (∂a/∂rho)_(T,x)
Hres = RT * [-T * (∂a/∂T)_(rho,x) + Z - 1]
Sres(v,T) = -R * [a + T * (∂a/∂T)_(rho,x)]
Sres(P,T) = Sres(v,T) + R*log(Z)
```

`Sres_J_mol_K` returns `Sres(v,T)`, matching the supplied frozen public table.
`Sres_PT_J_mol_K` returns the same-pressure ideal-gas reference specified in
Gross and Sadowski A.48. For example, public row PUB-03 is consistent with
`(Hres-Ares)/T - R*(Z-1)`; adding `R*log(Z)` changes its reference.

The supplied EgiChem field labelled compressibility factor displays Z-1.
This project always returns the full Z.

Composition derivatives are independent derivatives at fixed molecular
number density, as required by A.33. Internal differentiation does not
normalize perturbed fractions. Residual chemical potentials and fugacity
coefficients use:

```text
mu_i^res/(RT) = a + Z - 1 + a_xi - sum_j(x_j*a_xj)
lnphi_i = mu_i^res/(RT) - log(Z)
```

## Algorithms and scientific corrections

A small internal second-order differentiation type differentiates the same
Helmholtz expression for pressure, mechanical stability, caloric properties,
and chemical potentials. Root iterations do not require numerical pressure
derivatives. The hard-sphere expression is rearranged algebraically to avoid
density divisions and cancellation in the dilute limit.

The isotherm solver locates spinodals using mixed logarithmic and linear
packing-fraction samples, with local-minimum refinement near critical
conditions. It brackets pressure roots on the resulting monotonic intervals
and uses safeguarded Newton steps. Mechanically unstable roots are excluded.

`"vapor"` selects the lowest-density admissible root, `"liquid"` the highest,
and `"stable"` the root with minimum molar Gibbs energy at the supplied
composition. With one admissible root, all phase requests return that root.
This stable selection concerns homogeneous roots; it is not a multicomponent
flash or a global composition-stability calculation.

The packing fraction is restricted below pi/(3*sqrt(2)), following the
physical domain given in the supplied paper. A supplied zero density returns
the exact ideal-gas limit. Fixed-density evaluation can return negative
pressure because it evaluates the specified homogeneous density directly.

Binary bubble calculations solve equal component fugacities in log pressure
and vapor logit coordinates. They use damped Newton iterations, EOS-derived
pure saturation estimates where available, and multiple initial estimates.
Pure endpoints use equal-fugacity saturation calculations. Successful binary
results require distinct phase densities and logarithmic fugacity residuals
no greater than 1e-8. A small density-separation cutoff excludes collapsed
solutions at the critical limit.

The implementation incorporates the following distinctions from a literal
translation of the supplied Fortran and printed equations:

- The middle contact-function term uses `(1-eta)^2`, consistent with A.7.
- C1 is the reciprocal compressibility expression.
- Differentiating the chain free energy includes
  `-(m_i-1)*log(g_ii)` in its composition derivative; the printed A.35 omits it.
- Enthalpy differentiates reduced Helmholtz energy at fixed density, rather
  than dimensional energy along constant pressure.
- Explicit molar-density interfaces replace legacy mass-density inputs.
- The unfinished association routine and legacy temperature-inversion and
  auxiliary heat-capacity routines are not used.

Numerical failure returns `converged=false`, explanatory `message`, and NaN
required numerical outputs. Always inspect convergence before using results.
Finite searches do not certify coexistence for every possible parameter set;
a failed bubble calculation is reported rather than replaced by a trivial
same-phase solution.

## Validation material and delivery record

`test/public_reference.csv` transcribes all 20 supplied frozen reference rows,
converting temperature and pressure to SI. These data are used only by tests.
Reference comparisons allow for displayed rounding.

Self-tests cover manifest discovery, all 20 public states, pressure round
trips, free-energy derivatives, extensive chemical-potential derivatives,
entropy references, component permutation, pure endpoints, dilute limits,
explicit synthetic parameters, cryogenic branches, bubble fugacity equality,
and invalid-input handling.

The project was developed and reviewed in the tool-free conversation.
Reasoning review covered units, coefficients, derivative constraints, output
names, branch selection, endpoint handling, and failure reporting. Compilation
and numerical tests were not executed; no evaluator feedback was available.

The discovery manifest is `submission.toml`; the entry file is
`src/TitanPCSAFT.jl`.

Scientific sources supplied with the task:

- Gross, J. and Sadowski, G. (2001), *Perturbed-Chain SAFT: An Equation of State
  Based on a Perturbation Theory for Chain Molecules*, Ind. Eng. Chem. Res.
  40, 1244–1260, Table 1 and Appendix A.
  https://doi.org/10.1021/ie0003887
- Daniel Cordier's supplied Titan Fortran 2008 implementation and examples.
- Cordier et al. (2021), *Vertical compositional variations of liquid
  hydrocarbons in Titan's alkanofers*, supplied manuscript and parameter table.
- Supplied frozen component, interaction, and EgiChem public-reference tables.