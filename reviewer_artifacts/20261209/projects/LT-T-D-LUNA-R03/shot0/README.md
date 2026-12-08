# PCSAFTModel

Self-contained Julia implementation of the non-associating perturbed-chain statistical associating fluid theory (PC-SAFT) equation of state of Gross and Sadowski.

Only Julia standard-library functionality is used. No compound database, external thermodynamic package, lookup table, or association model is included.

## Public functions

```julia
using PCSAFTModel

T = 298.15
P = 1.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon_over_k = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon_over_k,
    molar_mass, kij, "stable"
)
```

`evaluate_state` accepts:

- `T_K`: temperature in K;
- `P_Pa`: pressure in Pa;
- `x`: normalized mole fractions;
- `m`: segment numbers;
- `sigma_A`: segment diameters in angstrom;
- `epsilon_K`: segment energy parameters `epsilon/k` in K;
- `molar_mass_g_mol`: molar masses in g/mol;
- `kij`: symmetric binary interaction matrix;
- `phase`: `"stable"`, `"vapor"`, or `"liquid"`.

It returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and `converged`. A mass-density field and packing fraction are also returned.

The fixed-density pressure interface is:

```julia
result = evaluate_pressure(
    T, rho_mol_m3, x, m, sigma, epsilon_over_k,
    kij, molar_mass
)
```

The molar-mass argument is optional for `evaluate_pressure`; it is not needed by the PC-SAFT pressure equation.

The binary isothermal bubble-point interface is:

```julia
bubble = bubble_point(
    110.0,
    [0.30, 0.70],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0]
)
```

## Conventions

External units are SI:

- temperature: K;
- pressure: Pa;
- molar density: mol/m3;
- mass density: kg/m3;
- residual Helmholtz energy: J/mol;
- residual enthalpy: J/mol;
- residual entropy: J/(mol K).

Segment diameter is explicitly supplied in angstrom. Internally, molar density is converted to molecules/angstrom3 using

```text
N_A = 6.02214076e23 mol^-1
1 angstrom = 1e-10 m
```

The gas constant is

```text
R = 8.31446261815324 J/(mol K)
```

The model is the non-associating Gross–Sadowski PC-SAFT model. Association and polar contributions are outside the submission scope.

`converged` is false when a numerical phase-density or bubble-point solution cannot be obtained. Invalid dimensions, nonphysical parameters, invalid compositions, nonpositive temperature, and nonpositive pressure or density raise `ArgumentError`.

The residual caloric conventions follow the supplied Gross–Sadowski appendix:

```text
Hres/(RT) = -T (∂a_res/∂T)_(rho,x) + Z - 1
Sres(P,T)/R = -T (∂a_res/∂T)_(rho,x) - a_res + log(Z)
```

where `a_res` is the reduced molar residual Helmholtz energy.