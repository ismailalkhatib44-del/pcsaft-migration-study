using Test
using TitanPCSAFT

const COMPONENTS = (
    (m = 1.2414, sigma = 3.2992, epsilon = 89.223, mass = 28.0134),
    (m = 1.0000, sigma = 3.7039, epsilon = 150.030, mass = 16.0425),
    (m = 2.0020, sigma = 3.6184, epsilon = 208.110, mass = 44.0956),
    (m = 3.0576, sigma = 3.7983, epsilon = 236.770, mass = 86.1754),
)

function inputs(indices, fractions, interaction = 0.0)
    components = [COMPONENTS[i] for i in indices]
    n = length(components)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (
        x = collect(fractions),
        m = [c.m for c in components],
        sigma = [c.sigma for c in components],
        epsilon = [c.epsilon for c in components],
        mass = [c.mass for c in components],
        kij = k,
    )
end

state(T, P, q, phase = "stable") =
    evaluate_state(T, P, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij, phase)

pressure(T, rho, q) =
    evaluate_pressure(T, rho, q.x, q.m, q.sigma, q.epsilon, q.kij)

# Supplied rounded public observations; used only as test assertions.
# Columns: components, T, P, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_STATES = [
    ((1,), 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        indices, T, P, x1, k, rho, Z, A, H, S = row
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        q = inputs(indices, x, k)
        s = state(T, P, q)
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol = 1.0e-3, atol = 0.02)
        @test isapprox(s.Z, Z; rtol = 1.0e-3, atol = 6.0e-5)
        @test isapprox(s.Ares_J_mol, A; rtol = 2.0e-3, atol = 0.02)
        @test isapprox(s.Hres_J_mol, H; rtol = 2.0e-3, atol = 0.10)
        @test isapprox(s.Sres_J_mol_K, S; rtol = 5.0e-3, atol = 0.002)
        p = pressure(T, s.rho_mol_m3, q)
        @test isapprox(p.P_Pa, P; rtol = 1.0e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                       s.Gres_J_mol; rtol = 1.0e-10, atol = 1.0e-8)
        @test isapprox(sum(q.x .* s.lnphi) * R * T,
                       s.Gres_J_mol; rtol = 1.0e-10, atol = 1.0e-8)
    end
end

const FUGACITY_CASES = [
    ((1,2), 298.15, 2.0e6, 0.50, 0.03, 0.9963840930005138, 0.9659449132277890),
    ((1,2), 298.15, 8.0e6, 0.25, 0.03, 1.0085434844332986, 0.8681690282688149),
    ((1,2), 298.15, 8.0e6, 0.50, 0.03, 0.9926169262072366, 0.8763960087998569),
    ((1,2), 298.15, 8.0e6, 0.75, 0.03, 0.9842800975189221, 0.8886797414182882),
    ((2,3), 423.15, 2.0e6, 0.50, 0.00, 1.0040696264200901, 0.9067117156274447),
    ((2,3), 423.15, 8.0e6, 0.25, 0.00, 1.1370345814561160, 0.6353221957889080),
]

@testset "Public fugacities" begin
    for (indices, T, P, x1, k, phi1, phi2) in FUGACITY_CASES
        q = inputs(indices, [x1, 1.0 - x1], k)
        s = state(T, P, q)
        @test isapprox(exp(s.lnphi[1]), phi1; rtol = 1.0e-3, atol = 1.0e-5)
        @test isapprox(exp(s.lnphi[2]), phi2; rtol = 1.0e-3, atol = 1.0e-5)
    end
end

@testset "Thermodynamic derivatives and input independence" begin
    # Synthetic explicit parameters, unrelated to the public component fixtures.
    q = (
        x = [0.37, 0.63], m = [1.34, 2.27], sigma = [3.41, 3.76],
        epsilon = [132.0, 213.0], mass = [25.0, 52.0],
        kij = [0.0 0.017; 0.017 0.0],
    )
    T, rho = 360.0, 2200.0
    base = pressure(T, rho, q)
    dr = rho * 1.0e-5
    ap = pressure(T, rho + dr, q).Ares_J_mol / (R * T)
    am = pressure(T, rho - dr, q).Ares_J_mol / (R * T)
    @test isapprox(base.Z - 1.0, rho * (ap - am) / (2.0 * dr);
                   rtol = 1.0e-7, atol = 1.0e-9)

    s = state(T, base.P_Pa, q)
    @test isapprox(s.rho_mol_m3, rho; rtol = 1.0e-8)
    dt = T * 1.0e-5
    Ap = pressure(T + dt, rho, q).Ares_J_mol
    Am = pressure(T - dt, rho, q).Ares_J_mol
    @test isapprox(s.Sres_J_mol_K, -(Ap - Am) / (2.0 * dt);
                   rtol = 1.0e-7, atol = 1.0e-8)

    # Independent extensive-Helmholtz finite difference: varying mole numbers
    # at fixed volume changes both composition and total molar density.
    volume = 1.0 / rho
    dn = 1.0e-5
    for i in 1:2
        np, nm = copy(q.x), copy(q.x)
        np[i] += dn
        nm[i] -= dn
        Np, Nm = sum(np), sum(nm)
        fp = evaluate_pressure(T, Np / volume, np / Np,
                               q.m, q.sigma, q.epsilon, q.kij)
        fm = evaluate_pressure(T, Nm / volume, nm / Nm,
                               q.m, q.sigma, q.epsilon, q.kij)
        mu = (Np * fp.Ares_J_mol - Nm * fm.Ares_J_mol) / (2.0 * dn * R * T)
        @test isapprox(mu, s.mu_res_over_RT[i]; rtol = 2.0e-7, atol = 1.0e-8)
    end

    perm = [2, 1]
    sp = evaluate_state(T, base.P_Pa, q.x[perm], q.m[perm], q.sigma[perm],
                        q.epsilon[perm], q.mass[perm], q.kij[perm, perm], "stable")
    @test isapprox(sp.rho_mol_m3, s.rho_mol_m3; rtol = 1.0e-10)
    @test isapprox(sp.lnphi, s.lnphi[perm]; rtol = 1.0e-9, atol = 1.0e-10)

    z = pressure(T, 0.0, q)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0

    pure = inputs((2,), [1.0])
    dilute = state(300.0, 0.01, pure, "vapor")
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.lnphi[1]) < 1.0e-8

    # Zero mole fractions retain a well-defined infinite-dilution coefficient.
    endpoint = inputs((1,2), [0.0, 1.0], 0.03)
    se = state(300.0, 1.0e6, endpoint)
    sc = state(300.0, 1.0e6, pure)
    @test isapprox(se.rho_mol_m3, sc.rho_mol_m3; rtol = 1.0e-10)
    @test all(isfinite, se.lnphi)
end

const BUBBLE_CASES = [
    ((1,2), 110.0, 0.20, 0.03, 472579.4669826363, 0.8243041722003566,
     26193.1270746566, 566.95110164253),
    ((1,2), 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.6197921733, 1104.25353593853),
    ((1,2), 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.7129016618, 1657.15713456892),
    ((2,3), 230.0, 0.20, 0.00, 1896717.722315702, 0.9344545956945454,
     14056.4066321456, 1111.40980423300),
    ((2,3), 230.0, 0.50, 0.00, 4772200.340716228, 0.9575369907804114,
     15309.8913205435, 3442.98279358996),
    ((2,3), 230.0, 0.65, 0.00, 6287002.442730186, 0.9527438055981285,
     15545.3200365138, 5413.73438665933),
    ((3,4), 320.0, 0.20, 0.00, 303604.0263022044, 0.8587860522549415,
     7852.11812911492, 120.034120258468),
    ((3,4), 320.0, 0.50, 0.00, 730617.8159013254, 0.9560060517865320,
     8788.39269658902, 307.078346038026),
    ((3,4), 320.0, 0.80, 0.00, 1219911.885996888, 0.9865035641696666,
     9816.18578764156, 557.638280735391),
]

@testset "Public binary bubble points" begin
    for (indices, T, x1, k, P, y1, rhoL, rhoV) in BUBBLE_CASES
        q = inputs(indices, [x1, 1.0 - x1], k)
        b = bubble_point(T, q.x, q.m, q.sigma, q.epsilon, q.mass, q.kij)
        @test b.converged
        @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
        @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
        @test maximum(abs, b.fugacity_log_residual) < 2.0e-9

        liquid = state(T, b.P_Pa, q, "liquid")
        vapor = evaluate_state(T, b.P_Pa, b.y_vapor, q.m, q.sigma,
                               q.epsilon, q.mass, q.kij, "vapor")
        @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol = 1.0e-6)
        @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol = 1.0e-6)
        @test maximum(abs, log.(q.x) .+ liquid.lnphi .-
                           log.(b.y_vapor) .- vapor.lnphi) < 1.0e-6
    end
end

@testset "Invalid inputs" begin
    q = inputs((1,2), [0.2, 0.8], 0.03)
    @test_throws ArgumentError state(0.0, 1.0e5, q)
    @test_throws ArgumentError state(100.0, -1.0, q)
    @test_throws ArgumentError state(100.0, 1.0e5, q, "unknown")
    @test_throws ArgumentError pressure(100.0, -1.0, q)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, [0.2, 0.7], q.m, q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, [-0.1, 1.1], q.m, q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, q.x, [1.0], q.sigma, q.epsilon, q.kij)
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, q.x, q.m, q.sigma, q.epsilon, [0.0 0.03; 0.02 0.0])
    @test_throws DomainError pressure(100.0, 1.0e9, q)
end