# PCSAFT.jl

This project is a self-contained Julia implementation of the non-associating
Perturbed-Chain SAFT equation of state described by Gross and Sadowski
(2001). It supports one- and two-component fluids using explicit parameters.
It has no non-standard-library dependencies.

Association and polar terms are intentionally outside its scope.

## Units and parameters

Public functions use:

- temperature in K;
- pressure in Pa;
- molar density in mol/m3;
- energy in J/mol;
- entropy in J/(mol K);
- molar mass in g/mol;
- `sigma_A` in angstrom.

`epsilon_K` is the segment energy divided by Boltzmann's constant, in K.
`m` is the segment number. `kij` must be symmetric with a zero diagonal.
The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `6.02214076e23 mol^-1`.

The returned residual entropy is the fixed-density residual quantity

`Sres/R = -T * d(ares/RT)/dT - ares/RT`.

This is the convention represented by the supplied frozen numerical
reference values. The pressure-reference entropy in Gross and Sadowski
eq. A.48 additionally contains `R*log(Z)` and is not returned here.

## Loading

From the project directory:

```julia
using Pkg
Pkg.activate(".")
using PCSAFT
```

## Homogeneous state

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.2414]
sigma = [3.2992]
epsilon = [89.223]
molar_mass = [28.0134]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

state.rho_mol_m3
state.Z
state.Ares_J_mol
state.Hres_J_mol
state.Sres_J_mol_K
state.lnphi
state.converged
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. Vapor and
liquid select the lowest- and highest-density mechanically stable roots.
The stable selector minimizes residual Gibbs energy among those roots.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 404.64, x, m, sigma, epsilon, kij
)

result.P_Pa
result.Z
result.Ares_J_mol
result.converged
```

## Binary bubble point

```julia
T = 110.0
x_liquid = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    T, x_liquid, m, sigma, epsilon, molar_mass, kij
)

if bubble.converged
    println(bubble.P_Pa)
    println(bubble.y_vapor)
    println(bubble.rho_liquid_mol_m3)
    println(bubble.rho_vapor_mol_m3)
end
```

Bubble-point results should only be used when `converged` is true.
Invalid dimensions, parameters, phases, or compositions raise clear
argument errors. A numerical state for which no physical density root can
be found also raises an error rather than returning an apparently valid
answer.

## Self-checks

Run:

```julia
using Pkg
Pkg.test()
```

The included tests check a frozen public nitrogen state, the pressure
identity `P = Z*rho*R*T`, fixed-density consistency, the ideal zero-density
limit, and validation behavior.