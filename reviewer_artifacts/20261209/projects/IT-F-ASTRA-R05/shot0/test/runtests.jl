using Test
using TitanPCSAFT

const COMPONENTS = (
    (m=1.2414, s=3.2992, e=89.223, M=28.0134),
    (m=1.0, s=3.7039, e=150.030, M=16.0425),
    (m=2.0020, s=3.6184, e=208.110, M=44.0956),
    (m=3.0576, s=3.7983, e=236.770, M=86.1754),
)

function parameters(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return [v.m for v in c], [v.s for v in c], [v.e for v in c],
           [v.M for v in c], kij
end

# Frozen public values are validation data only. They are never loaded
# or inspected by the EOS implementation.
const PUBLIC = [
    (1, 0, 298.15, 10., 1., 404.64, .9969, -7.9182, -68.22, -.1768),
    (1, 0, 298.15, 100., 1., 4062.73, .9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 10., 1., 411.07, .9813, -46.8815, -163.74, -.2367),
    (2, 0, 298.15, 100., 1., 4815.90, .8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 10., 1., 301.06, .9441, -199.8159, -615.21, -.5170),
    (3, 0, 423.15, 100., 1., 5864.61, .4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 10., 1., 243.31, .9018, -462.6493, -1444.48, -.9745),
    (4, 0, 548.15, 100., 1., 4475.52, .4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 20., .50, 822.09, .9814, -47.8709, -216.35, -.4103),
    (1, 2, 298.15, 80., .25, 3561.67, .9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 80., .50, 3431.49, .9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 80., .75, 3333.73, .9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 20., .50, 596.37, .9532, -169.1060, -580.44, -.5830),
    (2, 3, 423.15, 80., .25, 3259.66, .6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 80., .50, 2751.76, .8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 80., .75, 2483.84, .9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 20., .50, 491.64, .8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 80., .25, 3525.82, .4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 80., .50, 2820.63, .6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 80., .75, 2363.49, .7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Frozen public references" begin
    for row in PUBLIC
        i, j, T, bar, x1, density, z, ar, hr, sr = row
        indices = j == 0 ? [i] : [i, j]
        interaction = i == 1 && j == 2 ? .03 : 0.0
        m, s, e, M, k = parameters(indices, interaction)
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        state = evaluate_state(T, bar * 1e5, x, m, s, e, M, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, density; rtol=8e-4, atol=.02)
        @test isapprox(state.Z, z; rtol=8e-4, atol=6e-5)
        @test isapprox(state.Ares_J_mol, ar; rtol=3e-3, atol=.10)
        @test isapprox(state.Hres_J_mol, hr; rtol=3e-3, atol=.25)
        @test isapprox(state.Sres_J_mol_K, sr; rtol=3e-3, atol=.003)
    end
end

@testset "Thermodynamic identities and parameter symmetry" begin
    m, s, e, M, k = parameters([1, 2], .03)
    x, T, P = [.25, .75], 298.15, 8e6
    st = evaluate_state(T, P, x, m, s, e, M, k, "stable")
    @test st.converged
    rho = st.rho_mol_m3
    pr = evaluate_pressure(T, rho, x, m, s, e, k)
    @test isapprox(pr.P_Pa, P; rtol=1e-8)
    @test isapprox(pr.Z, st.Z; rtol=1e-12)

    h = 1e-4
    rp = evaluate_pressure(T, rho * (1 + h), x, m, s, e, k)
    rm = evaluate_pressure(T, rho * (1 - h), x, m, s, e, k)
    zd = 1 + (rp.Ares_J_mol - rm.Ares_J_mol) / (2h * R * T)
    @test isapprox(st.Z, zd; rtol=1e-7)

    tp = evaluate_pressure(T * (1 + h), rho, x, m, s, e, k)
    tm = evaluate_pressure(T * (1 - h), rho, x, m, s, e, k)
    entropy_fd = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2h * T)
    @test isapprox(st.Sres_J_mol_K, entropy_fd; rtol=2e-7, atol=1e-8)
    @test isapprox(st.Hres_J_mol,
                   st.Ares_J_mol + T * st.Sres_J_mol_K + R * T * (st.Z - 1);
                   rtol=1e-12)
    @test isapprox(sum(x .* st.lnphi),
                   st.Ares_J_mol / (R * T) + st.Z - 1 - log(st.Z);
                   atol=1e-12)

    perm = [2, 1]
    rev = evaluate_state(T, P, x[perm], m[perm], s[perm], e[perm],
                         M[perm], k[perm, perm], "stable")
    @test isapprox(rev.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(rev.lnphi, st.lnphi[perm]; rtol=1e-10, atol=1e-12)

    dilute = evaluate_pressure(T, 1e-8, x, m, s, e, k)
    @test abs(dilute.Z - 1) < 1e-9
    vacuum = evaluate_pressure(T, 0.0, x, m, s, e, k)
    @test vacuum.P_Pa == 0
    @test vacuum.Z == 1
    @test vacuum.Ares_J_mol == 0

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [.2, .2], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-.1, 1.1], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, [0. .1; .2 0.])
    @test_throws ArgumentError evaluate_state(T, -P, x, m, s, e, M, k, "stable")
end

@testset "Titan branches and binary equilibrium" begin
    m, s, e, M, k = parameters([1, 2], .03)
    x = [.2, .8]
    liquid = evaluate_state(90., 1.5e5, x, m, s, e, M, k, "liquid")
    vapor = evaluate_state(90., 1.5e5, x, m, s, e, M, k, "vapor")
    @test liquid.converged && vapor.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    b = bubble_point(110., x, m, s, e, M, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.; atol=1e-14)
        @test all(v -> 0 <= v <= 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110., b.P_Pa, x, m, s, e, M, k, "liquid")
        v = evaluate_state(110., b.P_Pa, b.y_vapor, m, s, e, M, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 2e-6
    end
end