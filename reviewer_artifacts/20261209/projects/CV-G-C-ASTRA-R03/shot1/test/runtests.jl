using Test
using GrossPCSAFT

const MASS = [28.0134, 16.0425, 44.0956, 86.1754]
const MSEG = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]

function parameters(ids; interaction=0.0)
    n = length(ids)
    k = zeros(n,n)
    if n == 2
        k[1,2] = interaction
        k[2,1] = interaction
    end
    return MSEG[ids], SIGMA[ids], EPSILON[ids], MASS[ids], k
end

@testset "Input validation and ideal-gas limit" begin
    m, s, e, mw, k = parameters([2])
    p = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0

    p = evaluate_pressure(300.0, 1.0e-7, [1.0], m, s, e, k)
    @test isapprox(p.Z, 1.0; atol=1.0e-9)
    @test isapprox(p.P_Pa, 1.0e-7*R*300.0; rtol=1.0e-9)

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, s, e, mw, k, "unknown")

    m, s, e, mw, k = parameters([1,2])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1,1.1], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5], m, s, e, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5], m, s, e, zeros(1,1))
end

@testset "Thermodynamic derivatives and component ordering" begin
    m, s, e, mw, k = parameters([1,2]; interaction=0.03)
    x = [0.25,0.75]
    T = 298.15
    P = 8.0e6
    state = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
    @test state.converged
    rho = state.rho_mol_m3
    p = evaluate_pressure(T, rho, x, m, s, e, k)
    @test isapprox(p.P_Pa, P; rtol=1.0e-8)
    @test isapprox(p.Z, state.Z; rtol=1.0e-12)
    @test isapprox(state.Z, P/(rho*R*T); rtol=1.0e-8)

    dr = rho*1.0e-5
    am = evaluate_pressure(T, rho-dr, x, m, s, e, k).Ares_J_mol/(R*T)
    ap = evaluate_pressure(T, rho+dr, x, m, s, e, k).Ares_J_mol/(R*T)
    @test isapprox(state.Z-1.0, rho*(ap-am)/(2.0*dr); rtol=1.0e-7, atol=1.0e-9)

    dt = 0.002
    Am = evaluate_pressure(T-dt, rho, x, m, s, e, k).Ares_J_mol
    Ap = evaluate_pressure(T+dt, rho, x, m, s, e, k).Ares_J_mol
    atm = Am/(R*(T-dt))
    atp = Ap/(R*(T+dt))
    expected_h = R*T*(-T*(atp-atm)/(2.0*dt)+state.Z-1.0)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=1.0e-7)

    # Equal-density entropy is -dAres/dT at fixed density and composition.
    @test isapprox(state.Sres_J_mol_K, -(Ap-Am)/(2.0*dt);
                   rtol=1.0e-7, atol=1.0e-8)
    @test isapprox(state.Sres_TP_J_mol_K-state.Sres_J_mol_K,
                   R*log(state.Z); rtol=1.0e-11, atol=1.0e-12)
    @test isapprox(state.Hres_J_mol-T*state.Sres_J_mol_K,
                   state.Ares_J_mol+R*T*(state.Z-1.0);
                   rtol=1.0e-11, atol=1.0e-9)
    @test isapprox(state.Gres_J_mol,
                   state.Hres_J_mol-T*state.Sres_TP_J_mol_K;
                   rtol=1.0e-11, atol=1.0e-9)
    @test isapprox(state.Gres_J_mol, R*T*sum(x .* state.lnphi);
                   rtol=1.0e-11, atol=1.0e-9)

    swapped = evaluate_state(T, P, reverse(x), reverse(m), reverse(s),
                             reverse(e), reverse(mw), k[[2,1],[2,1]], "stable")
    @test swapped.converged
    @test isapprox(swapped.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reverse(swapped.lnphi), state.lnphi; rtol=1.0e-9, atol=1.0e-10)

    endpoint = evaluate_state(T, P, [0.0,1.0], m, s, e, mw, k, "stable")
    pure = evaluate_state(T, P, [1.0], m[2:2], s[2:2], e[2:2],
                          mw[2:2], zeros(1,1), "stable")
    @test endpoint.converged && pure.converged
    @test isapprox(endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(endpoint.lnphi[2], pure.lnphi[1]; rtol=1.0e-9, atol=1.0e-10)
    @test all(isfinite, endpoint.lnphi)
end

# Public rows are validation data only; the implementation has no references
# to these identifiers or conditions. Entropy uses the equal-density ideal
# reference, related to the equal-pressure reference by A.47.
@testset "Twenty supplied public density, Z, Helmholtz, and entropy rows" begin
    rows = [
        ([1], 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -0.1768),
        ([1], 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -1.8113),
        ([2], 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -0.2367),
        ([2], 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -2.7223),
        ([3], 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -0.5170),
        ([3], 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -9.5284),
        ([4], 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -0.9745),
        ([4], 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17.4778),
        ([1,2], 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -0.4103),
        ([1,2], 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1.8976),
        ([1,2], 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -1.7182),
        ([1,2], 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -1.5698),
        ([2,3], 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -0.5830),
        ([2,3], 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4.1349),
        ([2,3], 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2.6569),
        ([2,3], 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1.7414),
        ([3,4], 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1.2304),
        ([3,4], 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -10.6481),
        ([3,4], 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -6.7525),
        ([3,4], 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -4.4211)
    ]
    for (ids, T, P, x1, interaction, rho_ref, z_ref, a_ref, s_ref) in rows
        m, s, e, mw, k = parameters(ids; interaction=interaction)
        x = length(ids) == 1 ? [1.0] : [x1,1.0-x1]
        result = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho_ref; rtol=0.003, atol=0.02)
        @test isapprox(result.Z, z_ref; rtol=0.003, atol=0.0001)
        @test isapprox(result.Ares_J_mol, a_ref; rtol=0.005, atol=0.1)
        @test abs(result.Sres_J_mol_K-s_ref) <= 0.005+0.005*abs(s_ref)
    end
end

@testset "Pure saturation and binary bubble equilibrium" begin
    m, s, e, mw, k = parameters([2])
    b = bubble_point(150.0, [1.0], m, s, e, mw, k)
    @test b.converged
    if b.converged
        l = evaluate_state(150.0, b.P_Pa, [1.0], m, s, e, mw, k, "liquid")
        v = evaluate_state(150.0, b.P_Pa, [1.0], m, s, e, mw, k, "vapor")
        @test l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(l.lnphi[1], v.lnphi[1]; atol=2.0e-7)
    end

    m, s, e, mw, k = parameters([3,4])
    x = [0.5,0.5]
    T = 330.0
    b = bubble_point(T, x, m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mw, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
        @test l.converged && v.converged
        residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs, residual) < 3.0e-7
        pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, s, e, k)
        pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, s, e, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=1.0e-7)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=1.0e-7)
    end
end