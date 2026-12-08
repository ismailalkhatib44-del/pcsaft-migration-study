using Test
using GrossPCSAFT

const RG = 8.31446261815324

const components = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(ids, interaction=0.0)
    m = [components[i][1] for i in ids]
    s = [components[i][2] for i in ids]
    e = [components[i][3] for i in ids]
    mass = [components[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return m, s, e, mass, k
end

# Inputs and rounded outputs from the supplied EgiChem public reference.
# Columns are component indices, temperature, pressure in bar, x1, kij,
# molar density, Z, residual A, residual H and equal-density residual S.
const public_rows = (
    ((1,), 298.15, 10.0, 1.00, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 100.0, 1.00, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 10.0, 1.00, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 100.0, 1.00, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 10.0, 1.00, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 100.0, 1.00, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 10.0, 1.00, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 100.0, 1.00, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 20.0, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 80.0, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 80.0, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 80.0, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 20.0, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 80.0, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 80.0, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 80.0, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 20.0, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 80.0, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 80.0, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 80.0, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public homogeneous states" begin
    for row in public_rows
        ids, T, bar, x1, interaction, rho, Z, A, H, S = row
        m, s, e, mass, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = bar * 1.0e5
        st = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=3.0e-4, atol=0.01)
        @test isapprox(st.Z, Z; rtol=3.0e-4, atol=6.0e-5)
        @test isapprox(st.Ares_J_mol, A; rtol=5.0e-4, atol=0.025)
        @test isapprox(st.Hres_J_mol, H; rtol=5.0e-4, atol=0.10)
        @test isapprox(st.Sres_J_mol_K, S; rtol=8.0e-4, atol=0.001)
        check = evaluate_pressure(T, st.rho_mol_m3, x, m, s, e, k)
        @test isapprox(check.P_Pa, P; rtol=2.0e-10)
        @test isapprox(check.Ares_J_mol, st.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(sum(x .* st.lnphi), st.Gres_J_mol / (RG * T);
                       atol=3.0e-12)
        @test isapprox(st.Hres_J_mol - T * st.Sres_TP_J_mol_K,
                       st.Gres_J_mol; atol=1.0e-8)
    end
end

@testset "Independent derivative checks" begin
    m, s, e, mass, k = parameters((2, 3), 0.017)
    x = [0.4, 0.6]
    T = 350.0
    rho = 1600.0
    p = evaluate_pressure(T, rho, x, m, s, e, k)
    h = 1.0e-5 * rho
    plus = evaluate_pressure(T, rho + h, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - h, x, m, s, e, k)
    dA = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h)
    @test isapprox(p.Z, 1.0 + rho * dA / (RG * T); rtol=2.0e-8)
    @test isapprox(p.dP_drho, (plus.P_Pa - minus.P_Pa) / (2.0 * h);
                   rtol=2.0e-8)

    st = evaluate_state(T, p.P_Pa, x, m, s, e, mass, k, "vapor")
    r = st.rho_mol_m3
    dt = 0.002
    ap = evaluate_pressure(T + dt, r, x, m, s, e, k).Ares_J_mol
    am = evaluate_pressure(T - dt, r, x, m, s, e, k).Ares_J_mol
    @test isapprox(st.Sres_J_mol_K, -(ap - am) / (2.0 * dt);
                   rtol=2.0e-7, atol=1.0e-8)

    dx = 1.0e-5
    xp = [x[1] + dx, x[2] - dx]
    xm = [x[1] - dx, x[2] + dx]
    axp = evaluate_pressure(T, r, xp, m, s, e, k).Ares_J_mol
    axm = evaluate_pressure(T, r, xm, m, s, e, k).Ares_J_mol
    @test isapprox(st.lnphi[1] - st.lnphi[2],
                   (axp - axm) / (2.0 * dx * RG * T);
                   rtol=2.0e-7, atol=1.0e-9)
end

@testset "Component order and pure limits" begin
    m, s, e, mass, k = parameters((1, 2), 0.03)
    x = [0.35, 0.65]
    a = evaluate_state(250.0, 4.0e6, x, m, s, e, mass, k, "stable")
    b = evaluate_state(250.0, 4.0e6, reverse(x), reverse(m),
                       reverse(s), reverse(e), reverse(mass), k, "stable")
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-11)
    @test all(isapprox.(a.lnphi, reverse(b.lnphi); atol=1.0e-10))

    pure = evaluate_pressure(250.0, 1500.0, [1.0], m[1:1], s[1:1],
                             e[1:1], zeros(1, 1))
    endpoint = evaluate_pressure(250.0, 1500.0, [1.0, 0.0], m, s, e, k)
    @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1.0e-12)
    ideal = evaluate_pressure(300.0, 1.0e-7, x, m, s, e, k)
    @test abs(ideal.Z - 1.0) < 1.0e-9
end

@testset "Binary bubble equilibrium" begin
    m, s, e, mass, k = parameters((3, 4))
    T = 320.0
    x = [0.4, 0.6]
    b = bubble_point(T, x, m, s, e, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-13)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T, b.P_Pa, x, m, s, e, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
        residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs.(residual)) < 1.0e-7
    end

    endpoint = bubble_point(T, [1.0, 0.0], m, s, e, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input validation" begin
    m, s, e, mass, k = parameters((1, 2))
    x = [0.5, 0.5]
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
                                                  [0.2, 0.2], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
                                                  [-0.1, 1.1], m, s, e, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, x,
                                                     [1.0], s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, s, e,
                                                  [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, s, e,
                                               mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, s, e,
                                               mass, k, "unknown")
end