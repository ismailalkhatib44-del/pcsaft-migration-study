# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state described by Gross and Sadowski (2001).

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom and segment energies as epsilon/k in kelvin.

The implementation supports one- and two-component systems with explicit molecular parameters, composition, and symmetric binary interaction parameters. It uses Julia standard-library functionality only.

The manifest is `submission.toml`, and the entry module is `src/PCSAFT.jl`.

The homogeneous-state result includes molar density, mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and `converged`.

The temperature derivative uses the standard centered finite-difference orientation, consistent with the thermodynamic definitions of residual enthalpy and entropy.