# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state of Gross and Sadowski (2001).

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in Å and segment energies as ε/k in K.

The implementation supports one- and two-component systems with explicit molecular parameters and symmetric binary interaction parameters. Only Julia standard-library functionality is used.

The homogeneous-state result includes density, mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and convergence status. Residual entropy is reported for the specified density/volume convention used by the supplied reference implementation.