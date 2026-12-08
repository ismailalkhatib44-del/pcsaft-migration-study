# Non-associating PC-SAFT in Julia

This project implements the hard-chain and dispersion terms of Gross and
Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260,
using the supplied paper, equation images, submission contract, and public
reference rows. It supports one or two components with explicit parameters.
There is no component database, association term, polar term, external
thermodynamic library, or network dependency.

The runtime implementation uses Base Julia. Tests additionally use the Test
standard library. Julia 1.8 or later is supported.

## Load and call

From the project directory, start Julia with `julia --project=.` and run:

    using PCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @assert state.converged
    pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

A binary bubble-point example is:

    bubble = bubble_point(
        320.0,
        [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2),
    )
    if bubble.converged
        println(bubble.P_Pa)
        println(bubble.y_vapor)
    else
        println(bubble.message)
    end

The evaluator can also load `src/PCSAFT.jl` directly with `include`.
`submission.toml` identifies that entry file, module `PCSAFT`, and the
three public function names.

## Inputs and outputs

Temperatures are K; pressures are Pa; densities are mol/m3; energies are
J/mol; entropies are J/(mol K). Segment diameters `sigma_A` are angstrom,
energy parameters `epsilon_K` are epsilon/k in K, and the explicitly named
molar-mass argument is g/mol.

All component arrays use the same order. Mole fractions must be finite,
nonnegative, and sum to one within 1e-8. Roundoff within that tolerance is
normalized. Parameters m, sigma, epsilon/k, and molar masses must be finite
and positive. Segment numbers below one are accepted. `kij` must be a
finite symmetric matrix with zero diagonal; symmetry and diagonal checks
allow 1e-12 roundoff. Caller arrays are copied and are not mutated.

`evaluate_state` returns:

- `rho_mol_m3`, `rho_kg_m3`, and calculated `P_Pa`;
- total `Z`, including the ideal-gas contribution of one;
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`;
- `Sres_TP_J_mol_K`, `lnphi`, and packing fraction `eta`;
- `converged` and a diagnostic `message`.

The pressure function returns `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and
`message`. It accepts zero density and returns the exact ideal-gas limit
there. At positive fixed density it evaluates the EOS without imposing
mechanical stability. A negative calculated pressure is therefore retained
as an EOS value.

The bubble function returns `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`.
Successful results also include the maximum logarithmic fugacity residual.
Exact pure-composition endpoints and one-component calls use saturation.

Invalid inputs raise `ArgumentError`. Numerical failure returns
`converged=false` with NaN property fields and a diagnostic message. Check
the flag before using results.

## Thermodynamic conventions

Let a denote the reduced residual Helmholtz energy Ares/(RT), and let a_T
be its temperature derivative at fixed molecular density and composition.

    Ares = R*T*a
    Hres = -R*T^2*a_T + R*T*(Z - 1)
    Sres_J_mol_K = -R*(a + T*a_T)
    Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)

The supplied public entropy rows use the fixed-temperature, fixed-density
ideal-gas reference. For example, the PUB-04 values satisfy

    Sres = (Hres - Ares)/T - R*(Z - 1).

That convention is used for the contract field `Sres_J_mol_K`. The additional
`Sres_TP_J_mol_K` field gives the pressure-reference entropy in Appendix
A.48. This distinction also means that Hres minus T times the contract
entropy is not the pressure-reference residual Gibbs energy.

Fugacity coefficients use Appendix A.32–A.33:

    lnphi_i = a + Z - 1 + a_xi - sum(x_j*a_xj) - log(Z).

Composition derivatives hold the other mole fractions fixed, without
renormalizing the internally perturbed composition. Residual Gibbs energy
at fixed T and P is RT times `a + Z - 1 - log(Z)`.

The reference table's displayed compressibility field is Z minus one.
This implementation always returns total Z.

Constants are R = 8.31446261815324 J/(mol K),
N_A = 6.02214076e23 mol^-1, and k_B = R/N_A. Molecular density in
angstrom^-3 is molar density times N_A times 1e-30.

## Numerical method and limits

The Helmholtz kernel implements Appendix A.3–A.19 and the supplied Table 1
coefficients. The hard-sphere expression is algebraically rearranged to
avoid division by packing fraction and uses `log1p` for dilute accuracy.
Pressure follows the analytical density derivatives A.25–A.31.

Temperature and composition derivatives use complex-step differentiation
of that analytic Helmholtz kernel, with no subtraction of nearly equal
real energies. This retains all diameter and chain-composition terms.
In particular, differentiation of A.4 includes the explicit
`-(m_k - 1)*log(g_kk)` term missing from printed A.35. Temperature
differentiation likewise follows A.7 directly rather than relying on
ambiguous derivative typography in the supplied pages.

Density searches cover packing fractions from zero to just below
pi/(3*sqrt(2)). A logarithmic and linear mesh, refined slope extrema, and
bracketed spinodal searches identify mechanically stable pressure
branches. Safeguarded Newton refinement solves pressure on each branch.

`"vapor"` selects the lowest-density available mechanically stable root.
`"liquid"` selects the highest-density one. Either may be metastable.
`"stable"` selects the lowest Gibbs-energy homogeneous root at the
specified composition. These selections coincide when only one root is
available. This is homogeneous phase selection, not a mixture flash or a
global composition-stability calculation.

Bubble calculations solve equality of both component fugacities using
log pressure and a vapor-composition logit. They use phase-specific
density branches, multiple EOS-derived starting points, damped Newton
steps, and a fugacity-substitution fallback. Both pressures, both
fugacity equalities, and distinct phase densities must pass acceptance
checks. Pure endpoints use a bracketed saturation fugacity equality.

Near-critical coalescence, extremely small saturation pressures, or
numerically extreme parameters can prevent convergence. Search meshes
and multiple starts improve coverage but do not constitute a proof of
finding every possible coexistence solution. Such failures are reported
rather than replaced by an assumed phase split.

## Self-checks and delivery status

Run the included checks with:

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public states with tolerances allowing
display rounding and small constant differences. Public rows and
component fixture names occur only in the test directory and are never
used by the implementation.

Additional tests cover input rejection, zero and dilute density,
pressure round trips, independent finite-difference thermodynamic
identities, composition-weighted fugacity, component-order invariance,
pure saturation, identical-component binary reduction, pure endpoints,
an actual binary bubble point, and absence of supercritical coexistence.

This artifact was prepared under the frozen tool-free envelope.
Equations, units, interfaces, derivative constraints, and solver failure
paths received a reasoning-based review. Compilation and numerical
self-checks were not executed, and no evaluator feedback was available.

The submission manifest is `submission.toml`; the entry file is
`src/PCSAFT.jl`; runnable self-checks are in `test/runtests.jl`.