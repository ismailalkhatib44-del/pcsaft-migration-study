using Test
using TitanPCSAFT

# Explicit parameters from the supplied public packet. These data are confined
# to tests and do not participate in the implementation.
const COMPONENTS = (
    (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (M=16.0425, m=1.0, sigma=3.7039, epsilon=150.030),
    (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function parameters(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    (m=[v.m for v in c], sigma=[v.sigma for v in c],
     epsilon=[v.epsilon for v in c], masses=[v.M for v in c], kij=kij)
end

function state(T, P, x, p, phase="stable")
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.masses, p.kij, phase)
end

function pressure(T, rho, x, p)
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

# T, pressure in bar, parameter indices, x1, kij, density, Z, Ares, Hres, Sres.
const PUBLIC_STATES = [
    (298.15, 10.0, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, (1, 2), 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, (1, 2), 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, (1, 2), 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, (1, 2), 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, (2, 3), 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, (2, 3), 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, (2, 3), 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, (2, 3), 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, (3, 4), 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, (3, 4), 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, (3, 4), 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, (3, 4), 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied density, Z and caloric examples" begin
    for row in PUBLIC_STATES
        T, Pbar, indices, x1, interaction, rho, Z, A, H, S = row
        p = parameters(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1 - x1]
        result = state(T, Pbar * 1.0e5, x, p)
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=2.0e-4, atol=0.02)
        @test isapprox(result.Z, Z; rtol=1.0e-4, atol=6.0e-5)
        @test isapprox(result.Ares_J_mol, A; rtol=2.0e-3, atol=0.1)
        @test isapprox(result.Hres_J_mol, H; rtol=2.0e-3, atol=0.1)
        @test isapprox(result.Sres_J_mol_K, S; rtol=3.0e-3, atol=0.002)
        direct = pressure(T, result.rho_mol_m3, x, p)
        @test isapprox(direct.P_Pa, Pbar * 1.0e5; rtol=1.0e-7)
        @test isapprox(result.Gres_J_mol,
                       result.Hres_J_mol - T * result.Sres_PT_J_mol_K;
                       atol=1.0e-8, rtol=1.0e-10)
        @test isapprox(sum(x .* result.lnphi) * R * T,
                       result.Gres_J_mol; atol=1.0e-8, rtol=1.0e-10)
    end
end

const FUGACITY_CASES = [
    (298.15, 2.0e6, (1, 2), 0.5, 0.03, 0.99638409300051378, 0.96594491322778897),
    (298.15, 8.0e6, (1, 2), 0.25, 0.03, 1.0085434844332986, 0.86816902826881492),
    (298.15, 8.0e6, (1, 2), 0.5, 0.03, 0.99261692620723663, 0.87639600879985691),
    (298.15, 8.0e6, (1, 2), 0.75, 0.03, 0.98428009751892209, 0.8886797414182882),
    (423.15, 2.0e6, (2, 3), 0.5, 0.0, 1.0040696264200901, 0.90671171562744468),
    (423.15, 8.0e6, (2, 3), 0.25, 0.0, 1.137034581456116, 0.63532219578890803)
]

@testset "Supplied fugacity examples" begin
    for (T, P, indices, x1, interaction, phi1, phi2) in FUGACITY_CASES
        p = parameters(indices, interaction)
        result = state(T, P, [x1, 1 - x1], p)
        @test isapprox(result.phi[1], phi1; rtol=0.001, atol=1.0e-5)
        @test isapprox(result.phi[2], phi2; rtol=0.001, atol=1.0e-5)
    end
end

const BUBBLE_CASES = [
    (110.0, (1, 2), 0.2, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, (1, 2), 0.5, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, (1, 2), 0.8, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, (2, 3), 0.2, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, (2, 3), 0.5, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, (2, 3), 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, (3, 4), 0.2, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, (3, 4), 0.5, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, (3, 4), 0.8, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906)
]

@testset "Supplied binary bubble examples" begin
    for (T, indices, x1, interaction, P, y1, rhol, rhov) in BUBBLE_CASES
        p = parameters(indices, interaction)
        x = [x1, 1 - x1]
        result = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.masses, p.kij)
        @test result.converged
        @test isapprox(result.P_Pa, P; rtol=0.005, atol=1000.0)
        @test isapprox(result.y_vapor[1], y1; atol=0.001)
        @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
        @test isapprox(result.rho_liquid_mol_m3, rhol; rtol=0.005, atol=0.1)
        @test isapprox(result.rho_vapor_mol_m3, rhov; rtol=0.005, atol=0.1)
        @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0
        liquid = state(T, result.P_Pa, x, p, "liquid")
        vapor = state(T, result.P_Pa, result.y_vapor, p, "vapor")
        equality = log.(x) .+ liquid.lnphi .-
                   log.(result.y_vapor) .- vapor.lnphi
        @test maximum(abs.(equality)) < 1.0e-6
        @test result.pressure_residual < 1.0e-7
    end
end

@testset "Derivative consistency, permutation and limits" begin
    p = parameters((1, 2), 0.03)
    T = 298.15
    x = [0.3, 0.7]
    rho = 2500.0
    h = 1.0e-5 * rho
    center = pressure(T, rho, x, p)
    am = pressure(T, rho - h, x, p).Ares_J_mol / (R * T)
    ap = pressure(T, rho + h, x, p).Ares_J_mol / (R * T)
    @test isapprox(center.Z - 1, rho * (ap - am) / (2 * h);
                   atol=1.0e-8, rtol=1.0e-7)

    a = state(T, 8.0e6, x, p)
    reversed = parameters((2, 1), 0.03)
    b = state(T, 8.0e6, reverse(x), reversed)
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(a.phi, reverse(b.phi); rtol=1.0e-10)
    @test isapprox(a.Hres_J_mol, b.Hres_J_mol; rtol=1.0e-10)
    @test isapprox(a.rho_mass_kg_m3,
                   a.rho_mol_m3 * sum(x .* p.masses) * 1.0e-3;
                   rtol=1.0e-12)

    vacuum = pressure(T, 0.0, x, p)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    dilute = state(T, 1.0e-3, x, p, "vapor")
    @test isapprox(dilute.rho_mol_m3, 1.0e-3 / (R * T); rtol=1.0e-7)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test maximum(abs.(dilute.lnphi)) < 1.0e-8
end

@testset "Input validation" begin
    p = parameters((1, 2), 0.03)
    @test_throws ArgumentError state(0.0, 1.0e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 0.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.2, 0.2], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [NaN, NaN], p)
    @test_throws DimensionMismatch state(300.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5, 0.5], p, "solid")
    @test_throws ArgumentError pressure(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon,
        [0.0 0.03; 0.04 0.0]
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [0.0, 1.0], p.sigma, p.epsilon, p.kij
    )
end