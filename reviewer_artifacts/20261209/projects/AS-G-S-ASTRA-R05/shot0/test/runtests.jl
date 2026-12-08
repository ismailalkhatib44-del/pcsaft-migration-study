using Test
using PCSAFT

const RG = 8.31446261815324

# Component rows from the supplied frozen parameter file:
# m, sigma/angstrom, epsilon/k/K, molar mass/(g/mol).
const PARAMS = [
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
]

function parameters(indices, interaction=0.0)
    m = [PARAMS[i][1] for i in indices]
    s = [PARAMS[i][2] for i in indices]
    e = [PARAMS[i][3] for i in indices]
    mw = [PARAMS[i][4] for i in indices]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1,2] = k[2,1] = interaction
    end
    m, s, e, mw, k
end

# T/K, P/Pa, component indices, x1, kij, expected rho, Z, A, H, S.
# These rows are tests only; the implementation never reads or matches them.
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public states" begin
    for row in PUBLIC_ROWS
        T, P, ids, x1, interaction, rho, z, a, h, s = row
        m, sig, e, mw, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1-x1]
        state = evaluate_state(T, P, x, m, sig, e, mw, k, "stable")
        @test state.converged
        # Reference values are rounded and use legacy physical constants.
        @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.015)
        @test isapprox(state.Z, z; rtol=5e-4, atol=6e-5)
        @test isapprox(state.Ares_J_mol, a; rtol=8e-4, atol=0.015)
        @test isapprox(state.Hres_J_mol, h; rtol=8e-4, atol=0.03)
        @test isapprox(state.Sres_J_mol_K, s; rtol=8e-4, atol=0.002)
        p = evaluate_pressure(T, state.rho_mol_m3, x, m, sig, e, k)
        @test isapprox(p.P_Pa, P; rtol=2e-8)
        @test isapprox(state.Hres_J_mol,
            state.Ares_J_mol+T*state.Sres_J_mol_K+RG*T*(state.Z-1);
            rtol=2e-12, atol=1e-9)
        @test isapprox(state.Gres_TP_J_mol,
            state.Hres_J_mol-T*state.Sres_TP_J_mol_K;
            rtol=2e-12, atol=1e-9)
        @test isapprox(sum(x .* state.lnphi),
            state.Gres_TP_J_mol/(RG*T); rtol=2e-11, atol=2e-12)
    end
end

@testset "Derivatives and permutation invariance" begin
    m, s, e, mw, k = parameters([2,3])
    T, P, x = 340.0, 2e6, [0.4, 0.6]
    st = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
    rho = st.rho_mol_m3
    dt = 0.005
    ap = evaluate_pressure(T+dt, rho, x, m, s, e, k).Ares_J_mol
    am = evaluate_pressure(T-dt, rho, x, m, s, e, k).Ares_J_mol
    @test isapprox(-(ap-am)/(2*dt), st.Sres_J_mol_K; rtol=2e-6, atol=1e-6)

    dr = rho*1e-5
    ap = evaluate_pressure(T, rho+dr, x, m, s, e, k).Ares_J_mol/(RG*T)
    am = evaluate_pressure(T, rho-dr, x, m, s, e, k).Ares_J_mol/(RG*T)
    @test isapprox(1+rho*(ap-am)/(2*dr), st.Z; rtol=2e-7, atol=1e-8)

    # Chemical potentials from total residual Helmholtz energy at fixed T,V.
    function total_A(amounts)
        N = sum(amounts)
        p = evaluate_pressure(T, rho*N, amounts/N, m, s, e, k)
        N*p.Ares_J_mol
    end
    dn = 1e-5
    for i in 1:2
        plus, minus = copy(x), copy(x)
        plus[i] += dn
        minus[i] -= dn
        mu = (total_A(plus)-total_A(minus))/(2*dn*RG*T)
        @test isapprox(mu-log(st.Z), st.lnphi[i]; rtol=2e-6, atol=2e-7)
    end
    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(s), reverse(e),
        reverse(mw), k[[2,1],[2,1]], "stable")
    @test isapprox(rev.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(reverse(rev.lnphi), st.lnphi; rtol=1e-9, atol=1e-11)
end

@testset "Limits and invalid inputs" begin
    m, s, e, mw, k = parameters([2])
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1e-3, [1.0], m, s, e, mw, k, "vapor")
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.lnphi[1]) < 1e-8
    @test_throws ArgumentError evaluate_pressure(-1.0, 10.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.8], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mw, k, "bad")
end

@testset "Binary bubble equilibrium" begin
    m, s, e, mw, k = parameters([3,4])
    T, x = 300.0, [0.5, 0.5]
    b = bubble_point(T, x, m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mw, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
        @test maximum(abs.(log.(x)+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 2e-7
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-8)
    end

    # A binary mixture of identical parameters must reduce to pure saturation.
    m = [1.0, 1.0]
    s = [3.7039, 3.7039]
    e = [150.03, 150.03]
    mw = [16.0425, 16.0425]
    k = zeros(2,2)
    b = bubble_point(150.0, [0.3,0.7], m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test isapprox(b.y_vapor, [0.3,0.7]; atol=1e-7)
    end
end