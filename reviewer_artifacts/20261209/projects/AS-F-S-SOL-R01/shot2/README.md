# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross-Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base and supports explicit component
parameters, Lorentz-Berthelot combining rules, symmetric binary interaction
parameters, homogeneous-state calculations, fixed-density pressure
calculations, residual fugacity coefficients, and binary isothermal bubble
points.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`molar_mass_g_mol` is supplied in g/mol, `sigma_A` in angstrom, and
`epsilon_K` as epsilon divided by Boltzmann's constant in K.

Constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

The manifest exposes:

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
convergence flag. The reported residual entropy uses the constant-volume
residual convention derived directly from the residual Helmholtz energy:
`Sres/R = -T*(d ares/dT)_rho - ares`. The phase selector is `"stable"`,
`"vapor"`, or `"liquid"`.

Density roots are bracketed over the physical packing-fraction interval and
refined by bisection. Caloric properties use a centered constant-density
temperature derivative of residual Helmholtz energy. Fugacity coefficients
use constant-volume mole-number derivatives.

The equations and universal dispersion coefficients follow Gross and
Sadowski, Industrial and Engineering Chemistry Research 40 (2001),
1244-1260, Appendix A. Association and polar terms are outside scope.