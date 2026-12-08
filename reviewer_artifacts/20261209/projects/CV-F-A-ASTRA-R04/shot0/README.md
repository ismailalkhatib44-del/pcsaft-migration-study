# PacketPCSAFT

Self-contained non-associating PC-SAFT for one- and two-component systems, using Gross and Sadowski (2001), Table 1 and Appendix A. Only Julia standard libraries are required. Component names and reference-case identifiers do not enter the implementation.

## Loading and usage

From the project directory, start Julia with `julia --project=.` and execute:

    using PacketPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(298.15, 2.0e6, [0.5, 0.5],
                           m, sigma, epsilon, mw, kij, "stable")

    fixed = evaluate_pressure(298.15, 822.0, [0.5, 0.5],
                              m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, [0.2, 0.8],
                          m, sigma, epsilon, mw, kij)

    @assert state.converged
    @assert fixed.converged
    @assert bubble.converged

Alternatively, include `src/PacketPCSAFT.jl` and use `.PacketPCSAFT`. No installation, downloaded data, or external thermodynamic package is needed.

## Inputs and outputs

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). The explicit exceptions are `sigma_A`, in angstrom, and the contract's `molar_mass_g_mol`, in g/mol. `epsilon_K` is epsilon divided by Boltzmann's constant, in K.

Constants are R = 8.31446261815324 J/(mol K), exact Avogadro constant N_A = 6.02214076e23 mol^-1, and 1 angstrom = 1e-10 m. Molecular number density in angstrom^-3 is molar density times N_A times 1e-30.

Parameters and composition must have matching lengths of one or two. Segment numbers, diameters, and molar masses must be positive. Energies may be zero to represent the hard-core limit. Interaction matrices must be finite, symmetric, and have zero diagonals. Compositions must be nonnegative and sum to one within 1e-8; only rounding-level normalization is performed. Temperature and requested pressure must be positive. Fixed-density evaluation accepts zero density.

All interfaces return named tuples. Check `converged` before using results. Invalid inputs raise clear errors; unsuccessful root or equilibrium searches return `converged=false` and NaN required properties.

`evaluate_pressure` also returns packing fraction and dP/drho. It evaluates the specified homogeneous density even when calculated pressure or mechanical slope is negative.

`evaluate_state` returns the required density, Z, residual Helmholtz energy, enthalpy, entropy, and both `lnphi` and `phi`. Additional fields include mass density, Gibbs energy, pressure residual, packing fraction, and available mechanically stable density roots. `lnphi` is preferable when exponentiating extreme chemical potentials would overflow.

## Thermodynamic conventions

Z is the full compressibility factor, including its ideal-gas value of one. Residual Helmholtz energy is Ares = R*T*a at the supplied temperature and density.

The supplied public entropy rows use an ideal gas at the same temperature and density. Accordingly:

    Sres_J_mol_K = -R*(a + T*da/dT)
    Hres_J_mol = R*T*(-T*da/dT + Z - 1)

The temperature derivative holds molar density and composition fixed. For example, the public methane row at 298.15 K and 10 bar is consistent with this entropy reference.

Appendix A.48 instead uses an ideal gas at the same temperature and pressure. This second convention is explicitly available as:

    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K

Fugacity coefficients use the usual pressure reference, including the subtraction of log(Z). Composition derivatives include the explicit composition dependence of the chain contribution.

## Numerical methods and limitations

All thermodynamic derivatives come from a small, internal second-order forward differentiation implementation applied to a single residual Helmholtz expression. Pressure, mechanical stability, caloric properties, and chemical potentials therefore share the same underlying equation. The hard-sphere expression is rearranged to remain regular at zero density.

Density calculations scan for spinodals and bracket pressure roots between turning points. Vapor selects the lowest mechanically stable density; liquid selects the highest. Either request can return the same root in a single-root region. Stable selects the smallest homogeneous Gibbs energy at the specified composition. This is root selection, not a composition stability analysis or a multiphase flash.

The bubble solver directly enforces pressure and component chemical-potential equality using logarithmic densities and a vapor-composition log ratio. It uses damped Newton iteration, regularized fallback directions, and multiple initial guesses derived from liquid chemical potentials. Its numerical Jacobian is taken with respect to these equilibrium variables; thermodynamic derivatives themselves use forward differentiation.

Accepted bubble solutions have positive pressure, positive mechanical slopes, distinct densities, small equilibrium residuals, and the outer liquid/vapor density roots. Pure composition endpoints are solved as saturation problems; a one-component input is also supported.

A finite spinodal scan and multistart search cannot guarantee every solution for arbitrary extreme parameters, multiple liquid phases, or states arbitrarily close to criticality. Bubble solutions whose relative density separation is below 1e-4 are rejected. Failure to find a split is reported without asserting that no split mathematically exists. Global tangent-plane stability and liquid-liquid equilibrium are outside this implementation.

## Self-checks and delivery note

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The test suite contains all 20 disclosed homogeneous reference states, six fugacity references, and nine bubble references. It also checks pressure and temperature derivative identities, the Gibbs/fugacity identity, component-order invariance, zero density, the hard-sphere limit, zero-composition components, and invalid inputs.

This submission was prepared under the tool-free envelope. No compilation or tests were executed. Reasoning-based review checked the coefficient transcription, reciprocal C1, density conversion, low-density algebra, derivative rules, chemical-potential projection, public entropy convention, phase-root selection, and rejection of coincident-density bubble solutions.

The manifest is `submission.toml`; the entry file is `src/PacketPCSAFT.jl`; the module is `PacketPCSAFT`.