# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski.

External units are K, Pa, mol/m^3, g/mol, angstrom, and epsilon/k in K.
Returned energies and entropies use J/mol and J/(mol K).

The gas constant is

`R = 8.31446261815324 J/(mol K)`

and Avogadro's constant is

`N_A = 6.02214076e23 mol^-1`.

The public interface is defined in `submission.toml`:

- `evaluate_pressure` evaluates a fixed-density state.
- `evaluate_state` solves density at a specified pressure.
- `bubble_point` solves an isothermal binary bubble point.

Only Julia standard-library functionality is used. Association and polar terms
are outside scope.