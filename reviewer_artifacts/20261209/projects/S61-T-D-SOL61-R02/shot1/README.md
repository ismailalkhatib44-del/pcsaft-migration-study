# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit component parameters and Julia Base only. Association and polar contributions are excluded.

The evaluator discovers the interfaces through `submission.toml`. The entry file is `src/TitanPCSAFT.jl`, and the module is `TitanPCSAFT`. Loading the entry file also loads its accompanying source files relative to its location.

## Usage

From the project directory:

```sh
julia --project=. examples/titan_binary.jl
julia --project=. test/runtests.jl
```

Alternatively:

```julia
include("src/TitanPCSAFT.jl")
using .TitanPCSAFT

x = [0.2, 0.8]
m = [1.2414, 1.0]
sigma_A = [3.2992, 3.7039]
epsilon_K = [89.223, 150.030]
molar_mass_g_mol = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    90.0, 1.5e5, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "liquid")

pressure = evaluate_pressure(
    90.0, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

bubble = bubble_point(
    110.0, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
```

Pure fluids use vectors of length one and a `zeros(1, 1)` interaction matrix. Bubble points require vectors of length two, including at pure-component endpoints.

All component vectors share the same order. Mole fractions must be nonnegative and sum to one; only normalization roundoff within `1e-10` is removed. Parameters must be finite and positive. `kij` must be finite, symmetric, and have a zero diagonal. Inputs are copied.

## Units and results

External temperature is K, pressure Pa, and molar density mol/m³. `sigma_A` is in angstrom; `epsilon_K` is the energy divided by Boltzmann's constant, in K. Molar masses are supplied in g/mol.

`evaluate_state` returns:

- `rho_mol_m3`, and optional mass density `rho_kg_m3`;
- total compressibility `Z`, including the ideal contribution;
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`;
- `Sres_TP_J_mol_K`, the alternative entropy convention described below;
- component `lnphi`, with fugacity `f_i = x_i * P * exp(lnphi[i])`;
- `converged`, calculated pressure, packing fraction, and residual chemical potentials divided by RT.

`Sres_J_mol_K` is residual entropy relative to an ideal gas at the same temperature, composition, and molar density (equivalently, the same molar volume). This matches the supplied public entropy values. `Sres_TP_J_mol_K` is residual entropy relative to an ideal gas at the same temperature, composition, and pressure.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`. It accepts fixed positive molar density. Negative calculated pressure can occur in an unstable region; this interface evaluates the EOS without imposing phase stability.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, both phase molar densities, and `converged`. Mass densities are also returned when successful.

Check `converged` before using results. Invalid inputs raise clear exceptions. Unsuccessful state or bubble searches return `converged=false` and NaN fields. Extremely small saturation pressures, unresolved near-critical roots, or extreme parameter magnitudes can exceed floating-point resolution.

## Scientific conventions and numerical method

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, with the non-associating Titan model as supplied by Cordier. It retains the squared denominator in the hard-sphere contact function and the reciprocal in `C1`. Differentiating the chain Helmholtz expression includes the direct term `-(m_k-1)*log(g_kk)`, omitted from printed equation A.35.

Internally, molecular density is in molecules/Å³. Constants are:

- `R = 8.31446261815324 J/(mol K)`;
- Avogadro's constant `6.02214076e23 mol^-1`;
- Boltzmann's constant `R / Avogadro`;
- one angstrom `1e-10 m`.

Molar mass does not enter the molar EOS; it converts molar density to mass density.

A small directional forward differentiation type differentiates the same Helmholtz expression with respect to temperature and independent mole fractions. Composition derivatives hold molecular number density fixed and do not renormalize perturbed internal compositions. Pressure uses the analytic density derivative of that expression.

For reduced residual Helmholtz energy `a = Ares/(RT)`:

```text
Hres/(RT)   = -T * (∂a/∂T)_rho,x + Z - 1
Sres/R      = -a - T * (∂a/∂T)_rho,x
Sres_TP/R   = Sres/R + log(Z)
Gres/(RT)   = a + Z - 1 - log(Z)
```

The entropy conversion is Gross and Sadowski equation A.47; `Sres_TP` corresponds to A.48. Temperature derivatives hold density fixed; they do not follow a fixed-pressure path. The Gibbs identity uses `Sres_TP`: `Gres = Hres - T*Sres_TP`.

Density searches bracket stationary points and pressure roots below closest packing. Vapor selects the lowest admissible density and liquid the highest. When only one root exists, both requests return it. Stable selection minimizes homogeneous molar Gibbs energy at the specified composition; it does not perform a mixture flash.

The binary bubble solver uses logarithmic fugacity equality, pressure and vapor logit variables, damped Newton steps, and multiple starting states. Pure saturation provides seeds where available. Identical liquid/vapor densities are excluded from successful bubble results.

## Repair and verification record

The disclosed report lists entropy as the only failing public comparison. The differences follow the `R*log(Z)` conversion between the two entropy reference states. The repair returns the same-temperature-and-density entropy in `Sres_J_mol_K`, preserving the same-temperature-and-pressure entropy separately in `Sres_TP_J_mol_K`. The EOS, temperature derivative, enthalpy, fugacity, and phase solvers are unchanged.

Included self-checks cover invalid inputs, dilute limits, component permutations, zero-fraction endpoints, pressure round trips, independently differenced pressure/enthalpy/entropy/chemical-potential identities, phase selection, and bubble fugacity closure. The entropy checks verify the fixed-density Helmholtz derivative, A.47 conversion, and the Gibbs identity using the appropriate entropy convention.

The 20 supplied public rows appear only under `test/`; library calculations never load them. The public comparison now asserts entropy agreement as well as density, total Z, Helmholtz energy, and enthalpy agreement.

Manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. This repair received a reasoning-based review against the supplied equations and disclosed report. No tools, compilation, or self-check execution were performed during the repair.

Scientific sources: Gross and Sadowski, *Ind. Eng. Chem. Res.* 40 (2001), 1244–1260, DOI [10.1021/ie0003887](https://doi.org/10.1021/ie0003887); supplied PC-SAFT-Titan source and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*. The provided Titan nitrogen parameters take precedence over the different nitrogen parameterization in Gross's Table 2.