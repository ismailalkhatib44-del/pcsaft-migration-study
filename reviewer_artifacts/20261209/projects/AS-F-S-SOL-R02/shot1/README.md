# PCSAFT.jl

A self-contained implementation of the non-associating perturbed-chain SAFT equation of state from Gross and Sadowski, *Ind. Eng. Chem. Res.* **40** (2001), 1244–1260.

The implementation supports pure fluids and mixtures with explicit component parameters. Association and polar contributions are outside its scope.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is supplied in angstrom.

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Residual energies: J/mol
- Residual entropy: J/(mol K)
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `N_A = 6.02214076e23 mol^-1`. Residual Helmholtz energy, enthalpy, and entropy are evaluated from the reduced residual Helmholtz energy. `Sres_J_mol_K` uses the fixed-volume residual entropy convention, `-R(ares + T dares/dT)`, matching the supplied reference results. Fugacity coefficients are obtained from the derivative of the extensive residual Helmholtz energy at constant temperature and volume.

## Loading

```julia
using Pkg
Pkg.activate(".")
using PCSAFT
```

The evaluator discovers the API through `submission.toml`; the entry file is `src/PCSAFT.jl`.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15,
    411.0,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    zeros(1, 1)
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.0],
    [3.7039],
    [150.03],
    [16.0425],
    zeros(1, 1),
    "stable"
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. The result contains molar and mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag. `"stable"` compares the residual Gibbs energy of all density roots.

## Binary bubble point

```julia
bubble = bubble_point(
    300.0,
    [0.5, 0.5],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.11, 236.77],
    [44.0956, 86.1754],
    zeros(2, 2)
)
```

The result contains `P_Pa`, normalized `y_vapor`, liquid and vapor molar densities, and `converged`. Bubble calculations require two nonzero liquid mole fractions and distinct liquid and vapor roots.

## Validation behavior

Dimensions, composition normalization, positive temperatures and densities, positive component parameters, symmetric interaction matrices, and zero interaction-matrix diagonals are checked explicitly. States beyond the hard-sphere closest-packing limit are reported as unconverged.

The smoke tests exercise pure and mixture pressure calculations, pressure-to-density inversion, residual properties, fugacity output, the residual-entropy identity, unit conversion, and invalid-input rejection. Run them with:

```julia
using Pkg
Pkg.test()
```