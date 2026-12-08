# PCSAFT.jl

Self-contained Julia implementation of non-associating PC-SAFT using only Julia
standard functionality.

External units are K, Pa, mol/m³, kg/m³, J/mol, J/(mol K), Å for segment
diameter, and K for epsilon/k. The gas constant is
`R = 8.31446261815324 J/(mol K)`.

The returned residual entropy follows the fixed-density `(rho,T)` convention
used by the supplied reference values:
`Sres/R = -T*(∂a_res/∂T)_rho - a_res`.

Public interfaces are described by `submission.toml`.