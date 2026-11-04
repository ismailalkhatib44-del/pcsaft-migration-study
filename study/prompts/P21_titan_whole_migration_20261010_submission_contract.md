# Frozen Julia PC-SAFT submission contract

This contract defines the interoperability boundary and observable deliverables used by the evaluator. It does not
prescribe equations, numerical algorithms, code architecture, or a validation strategy.

## Scope

The following non-associating one- and two-component PC-SAFT interfaces are minimum requirements. Preserve additional supplied scientific capabilities and supported source inputs through additional interfaces.
Inputs are explicit parameters, not compound names. Source functionality documented as unfinished need not be made functional. Additional source features are within migration scope. The implementation
must support arbitrary valid values of `m`, `sigma`, `epsilon/k`, molar mass, composition, and symmetric `kij`.

Use SI externally: K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). `sigma_A` is the one explicitly non-SI input and is
given in angstrom. Use `R = 8.31446261815324 J/(mol K)` and document any other constants.

## Dependency boundary

Only Julia standard-library modules are allowed. Do not call an external thermodynamic implementation, web service,
executable, foreign-language library, or precomputed lookup table. Public reference rows may be used for validation,
but the implementation must remain parameterized and must not identify a case by its public identifier or inputs.

## Submission manifest

Place `submission.toml` at the submission root:

```toml
entry_file = "src/YourModule.jl"
module_name = "YourModule"
state_function = "evaluate_state"
pressure_function = "evaluate_pressure"
bubble_function = "bubble_point"
```

Names are chosen by the submission and discovered from this manifest. `entry_file` must remain inside the submission.

## Required interfaces

All returned objects may be a `NamedTuple` or dictionary with symbol/string keys.

### Homogeneous state

`state_function(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

- vectors use the same component order and sum-normalized `x`;
- `kij` is a symmetric matrix with zero diagonal;
- `phase` is `"stable"`, `"vapor"`, or `"liquid"`;
- required outputs: `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`;
- also return `phi` or `lnphi`, plus `converged`;
- use the thermodynamic definitions and conventions represented in the supplied scientific and public materials.

### Fixed-density pressure

`pressure_function(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Return `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

### Isothermal binary bubble point

`bubble_function(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Return `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Project quality and behavior

- Include `Project.toml`, source, and concise usage documentation.
- Reject invalid dimensions, nonpositive temperature/pressure, and invalid compositions clearly.
- Report unsuccessful calculations through `converged` or a clear error rather than presenting them as valid results.
- Natural source examples may be retained or recreated as self-tests.

## Public material and finalization

The supplied public table contains 20 known states and expected values. Perform reasoning-based checks before final submission; tools and compilation are unavailable during generation. The official evaluator is run only after the artifact is frozen and provides no
feedback during the one-shot attempt. Finish with a loadable project and a short final note identifying the manifest,
entry file, and self-checks performed.
