# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

External units are SI. The only non-SI input is `sigma_A`, supplied in angstrom.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.