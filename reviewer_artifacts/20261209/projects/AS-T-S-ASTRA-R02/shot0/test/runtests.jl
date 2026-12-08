using Test
using TitanPCSAFT

const n2 = (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134)
const ch4 = (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425)
const propane = (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956)
const hexane = (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)

function inputs(components, k=0.0)
    n = length(components)
    kij = zeros(n,n)
    if n == 2
        kij[1,2] = kij[2,1] = k
    end
    return ([c.m for c in components],
            [c.sigma for c in components],
            [c.epsilon for c in components],
            [c.mass for c in components], kij)
end

@testset "Input validation and ideal limit" begin
    m, s, e, mass, k = inputs([ch4])
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [NaN], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5], m, s, e, zeros(2,2))
    z = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 0.01, [1.0], m, s, e, mass, k, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test abs(dilute.lnphi[1]) < 1e-8
end

@testset "Hard-sphere analytic limit" begin
    T, rho = 300.0, 3000.0
    state = evaluate_pressure(T, rho, [1.0], [1.0], [3.5], [0.0], zeros(1,1))
    eta = state.eta
    expected_Z = (1+eta+eta^2-eta^3)/(1-eta)^3
    expected_a = (4eta-3eta^2)/(1-eta)^2
    @test isapprox(state.Z, expected_Z; rtol=1e-12)
    @test isapprox(state.Ares_J_mol/(R*T), expected_a; rtol=1e-12)
end

@testset "Thermodynamic identities and permutation" begin
    m, s, e, mass, k = inputs([n2, ch4], 0.03)
    T, P, x = 298.15, 8e6, [0.25,0.75]
    st = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
    rho = st.rho_mol_m3
    direct = evaluate_pressure(T, rho, x, m, s, e, k)
    @test isapprox(direct.P_Pa, P; rtol=3e-8)
    @test isapprox(st.Z, P/(rho*R*T); rtol=3e-8)

    drho = rho*1e-4
    ap = evaluate_pressure(T, rho+drho, x, m, s, e, k).Ares_J_mol/(R*T)
    am = evaluate_pressure(T, rho-drho, x, m, s, e, k).Ares_J_mol/(R*T)
    @test isapprox(st.Z-1, rho*(ap-am)/(2drho); rtol=2e-6, atol=1e-9)

    dT = T*1e-4
    apT = evaluate_pressure(T+dT, rho, x, m, s, e, k).Ares_J_mol/(R*(T+dT))
    amT = evaluate_pressure(T-dT, rho, x, m, s, e, k).Ares_J_mol/(R*(T-dT))
    h = R*T*(-T*(apT-amT)/(2dT)+st.Z-1)
    @test isapprox(st.Hres_J_mol, h; rtol=2e-6)
    @test isapprox(st.Sres_TP_J_mol_K-st.Sres_J_mol_K, R*log(st.Z); atol=1e-11)
    @test isapprox(st.Hres_J_mol-T*st.Sres_TP_J_mol_K,
                   st.Gres_J_mol; atol=1e-8)
    @test isapprox(R*T*sum(x .* st.lnphi), st.Gres_J_mol; atol=1e-8)
    @test isapprox(st.Hres_J_mol-T*st.Sres_J_mol_K,
                   st.Ares_J_mol+R*T*(st.Z-1); atol=1e-8)

    perm = [2,1]
    other = evaluate_state(T, P, x[perm], m[perm], s[perm], e[perm],
                           mass[perm], k[perm,perm], "stable")
    @test isapprox(other.rho_mol_m3, rho; rtol=1e-11)
    @test all(isapprox.(other.lnphi, st.lnphi[perm]; atol=1e-10))
end

# Frozen public reference rows are validation data only. The EOS never reads
# or dispatches on this table. Columns: rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_EXPECTED = [
    404.64   0.9969    -7.9182      -68.22    -0.1768
    4062.73  0.9929   -50.5755     -608.18    -1.8113
    411.07   0.9813   -46.8815     -163.74    -0.2367
    4815.90  0.8376  -478.8895    -1693.05    -2.7223
    301.06   0.9441  -199.8159     -615.21    -0.5170
    5864.61  0.4847 -2836.5004    -8681.56    -9.5284
    243.31   0.9018  -462.6493    -1444.48    -0.9745
    4475.52  0.4903 -5208.2323   -17111.90   -17.4778
    822.09   0.9814   -47.8709     -216.35    -0.4103
    3561.67  0.9061  -269.2326    -1067.81    -1.8976
    3431.49  0.9405  -177.2957     -837.18    -1.7182
    3333.73  0.9680  -103.8937     -651.16    -1.5698
    596.37   0.9532  -169.1060     -580.44    -0.5830
    3259.66  0.6976 -1287.0971    -4100.81    -4.1349
    2751.76  0.8263  -706.2933    -2441.60    -2.6569
    2483.84  0.9155  -339.8320    -1374.14    -1.7414
    491.64   0.8926  -512.7661    -1676.75    -1.2304
    3525.82  0.4978 -3623.4371   -11748.81   -10.6481
    2820.63  0.6223 -2363.0848    -7785.79    -6.7525
    2363.49  0.7427 -1472.5881    -5068.77    -4.4211
]

@testset "Twenty supplied public states" begin
    cases = []
    for (component, T) in ((n2,298.15), (ch4,298.15),
                           (propane,423.15), (hexane,548.15))
        for P in (1e6,1e7)
            push!(cases, (T=T, P=P, x=[1.0], components=[component], k=0.0))
        end
    end
    for (components,T,k) in (([n2,ch4],298.15,0.03),
                             ([ch4,propane],423.15,0.0),
                             ([propane,hexane],548.15,0.0))
        for (P,x1) in ((2e6,0.5),(8e6,0.25),(8e6,0.5),(8e6,0.75))
            push!(cases, (T=T, P=P, x=[x1,1-x1], components=components, k=k))
        end
    end
    for (i, c) in enumerate(cases)
        m, s, e, mass, k = inputs(c.components, c.k)
        st = evaluate_state(c.T, c.P, c.x, m, s, e, mass, k, "stable")
        @test st.converged
        actual = (st.rho_mol_m3, st.Z, st.Ares_J_mol,
                  st.Hres_J_mol, st.Sres_J_mol_K)
        for j in 1:5
            @test isapprox(actual[j], PUBLIC_EXPECTED[i,j]; rtol=3e-3, atol=1e-4)
        end
    end
end

@testset "Cryogenic branches and binary coexistence" begin
    m, s, e, mass, k = inputs([n2,ch4], 0.03)
    x = [0.2,0.8]
    L = evaluate_state(90.0, 1.5e5, x, m, s, e, mass, k, "liquid")
    V = evaluate_state(90.0, 1.5e5, x, m, s, e, mass, k, "vapor")
    @test L.rho_mol_m3 > V.rho_mol_m3
    @test L.converged && V.converged

    bp = bubble_point(110.0, x, m, s, e, mass, k)
    @test bp.converged
    if bp.converged
        @test isapprox(sum(bp.y_vapor), 1.0; atol=1e-14)
        @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3
        liq = evaluate_state(110.0, bp.P_Pa, x, m, s, e, mass, k, "liquid")
        vap = evaluate_state(110.0, bp.P_Pa, bp.y_vapor, m, s, e, mass, k, "vapor")
        residual = log.(x) .+ liq.lnphi .- log.(bp.y_vapor) .- vap.lnphi
        @test maximum(abs.(residual)) < 1e-6
        @test isapprox(liq.rho_mol_m3, bp.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(vap.rho_mol_m3, bp.rho_vapor_mol_m3; rtol=1e-8)
    end

    endpoint = bubble_point(110.0, [0.0,1.0], m, s, e, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0,1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end