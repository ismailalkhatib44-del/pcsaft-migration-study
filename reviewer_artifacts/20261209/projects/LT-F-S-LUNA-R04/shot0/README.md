# YourModule

Self-contained Julia implementation of the non-associating perturbed-chain SAFT
(PC-SAFT) equation of state for pure fluids and binary mixtures.

The implementation uses SI units externally:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Helmholtz energy and enthalpy: J/mol
- Entropy: J/(mol K)
- Segment diameter `sigma_A`: Å
- Segment energy `epsilon_K`: K
- Molar mass input: g/mol

The gas constant is `R = 8.31446261815324 J/(mol K)`. The Avogadro
constant is `6.02214076e23 mol⁻¹`.

Example:

```julia
using YourModule

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
pressure = evaluate_pressure(T, 400.0, x, m, sigma, epsilon, kij)
```

For a binary isothermal bubble calculation:

```julia
xliq = [0.5, 0.5]
result = bubble_point(
    423.15, xliq,
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

The model includes the hard-chain reference contribution, the Gross–Sadowski
dispersion contribution, temperature-dependent Barker–Henderson segment
diameters, Lorentz segment diameters, Berthelot energy combining, and symmetric
binary interaction parameters. Association and polar contributions are not
included.