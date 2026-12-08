# PCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT model described by Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244–1260, and the supplied Gross Fortran reference. It supports explicit parameters for one or two components. Association and polar contributions are outside its scope.

Load the package with `using PCSAFT` under `julia --project=.`. Run the examples with `julia --project=. examples/usage.jl`. No package downloads are required; the implementation uses Julia's LinearAlgebra standard library.

The evaluator manifest is `submission.toml`. It identifies `src/PCSAFT.jl`, module `PCSAFT`, and the following functions:

- `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

All component vectors use the same order. Compositions must be nonnegative and sum to one within rounding tolerance. `kij` must be a symmetric matrix with zero diagonal. Segment numbers, diameters, and molar masses must be positive. Energy parameters may be zero for an athermal limit. Parameters are evaluated directly; component names and public case identifiers are absent from the implementation.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). The diameter input `sigma_A` is in angstrom, `epsilon_K` is epsilon divided by Boltzmann's constant in K, and the molar mass input is in g/mol. Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m.

`evaluate_state` returns `rho_mol_m3`, total `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density, packing fraction, pressure-reference residual entropy, residual Gibbs energy, and a diagnostic message. Fugacity coefficients can be obtained with `exp.(result.lnphi)`.

The phase argument is `"vapor"`, `"liquid"`, or `"stable"`. Vapor selects the lowest mechanically stable density root, liquid selects the highest, and stable selects the lowest Gibbs energy among those roots at the supplied composition. A single mechanically stable root serves all three phase requests. This selection concerns homogeneous states at fixed composition.

`evaluate_pressure` returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged` at the specified density. It does not select stability and can evaluate a negative-pressure or mechanically unstable part of an isotherm. Zero density returns P = 0, Z = 1, and Ares = 0. Densities beyond the hard-sphere closest-packing bound are rejected.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Binary liquid composition may be a vector or its first component's scalar mole fraction. Pure endpoints, and length-one inputs, use a pure saturation calculation. The solver checks pressure equality, chemical-potential equality, mechanical stability, branch selection, and distinct densities. If no verified coexistence point is found, it returns `converged=false` with NaN numerical outputs and a message.

Invalid inputs raise ArgumentError or DomainError. Numerical failures are reported through `converged=false`. Always inspect this field before using results.

The implementation uses full-precision coefficients from the Fortran packet, including the multipliers in the second-order coefficient assignments. Equation A.11 uses the documented reciprocal correction. All properties share the same residual Helmholtz expression. Temperature derivatives hold molar density fixed; composition derivatives treat mole fractions independently before applying equation A.33. Packing fraction and molecular number density are distinguished explicitly. The legacy standalone TEST call, unrestricted Newton iteration, reversed objective arguments, and uninitialized outer caloric values are not carried into the interfaces.

There is an entropy-reference discrepancy in the supplied materials. The public entropy rows match the residual at fixed density and temperature, whereas Appendix A.48 and the Fortran H_EOS routine give the residual relative to an ideal gas at the same pressure and temperature. To make both conventions available, this package returns:

- `Sres_J_mol_K = -R * (a + T * da/dT)`, matching the public rows.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R * log(Z)`, matching Appendix A.48.

Here a = Ares/(RT). The other definitions are Hres = RT * (Z - 1 - T * da/dT) and Gres(P,T) = RT * (a + Z - 1 - log(Z)). Consequently, Gres = Hres - T * Sres_PT. The returned `Z` includes the ideal contribution; the public field described as a compressibility factor displayed Z - 1.

Run the prepared self-checks with `julia --project=. test/runtests.jl` or `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover all 20 supplied public states with tolerances for displayed precision, independent finite-difference thermodynamic checks, pressure round trips, dilute limits, component permutation, zero mole fractions, bubble fugacity equality, pure endpoints, and input rejection. Public reference values occur only in the tests.

Frozen-delivery note: the manifest is `submission.toml`, the entry file is `src/PCSAFT.jl`, and the project received a reasoning-based consistency review against the supplied source, equations, and contract. Compilation and numerical self-checks were not executed because this delivery used the required tool-free envelope.