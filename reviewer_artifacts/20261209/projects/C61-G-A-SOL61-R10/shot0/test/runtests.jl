using Test
using PCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mw=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mw=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mw=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mw=86.1754)
]

function parameters(indices, interaction=0.0)
    c = COMPONENTS[indices]
    n = length(c)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return (
        m=[p.m for p in c],
        sigma=[p.sigma for p in c],
        epsilon=[p.epsilon for p in c],
        mw=[p.mw for p in c], kij=kij
    )
end

function state(T, P, x, p, phase="stable")
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mw, p.kij, phase)
end

function pressure(T, rho, x, p)
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

# Rows are validation fixtures only. The implementation does not access them.
# Columns: density, Z, Ares, Hres, density-reference Sres.
const PUBLIC_REFERENCE = [
    (404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied density and caloric reference" begin
    inputs = []
    for (index, T) in zip(1:4, (298.15, 298.15, 423.15, 548.15))
        p = parameters([index])
        for P in (1.0e6, 1.0e7)
            push!(inputs, (T, P, [1.0], p))
        end
    end
    for (indices, T, interaction) in (
            ([1, 2], 298.15, 0.03),
            ([2, 3], 423.15, 0.0),
            ([3, 4], 548.15, 0.0))
        p = parameters(indices, interaction)
        push!(inputs, (T, 2.0e6, [0.5, 0.5], p))
        for x1 in (0.25, 0.5, 0.75)
            push!(inputs, (T, 8.0e6, [x1, 1.0 - x1], p))
        end
    end
    for (input, expected) in zip(inputs, PUBLIC_REFERENCE)
        T, P, x, p = input
        result = state(T, P, x, p)
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, expected[1]; rtol=0.001, atol=0.02)
            @test isapprox(result.Z, expected[2]; rtol=0.001, atol=0.0001)
            @test isapprox(result.Ares_J_mol, expected[3]; rtol=0.002, atol=0.15)
            @test isapprox(result.Hres_J_mol, expected[4]; rtol=0.002, atol=0.3)
            @test isapprox(result.Sres_J_mol_K, expected[5]; rtol=0.002, atol=0.002)
            fixed = pressure(T, result.rho_mol_m3, x, p)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=1.0e-9)
        end
    end
end

@testset "Supplied fugacity reference" begin
    fixtures = [
        ([1, 2], 298.15, 2.0e6, 0.50, 0.03,
            [0.99638409300051378, 0.96594491322778897]),
        ([1, 2], 298.15, 8.0e6, 0.25, 0.03,
            [1.0085434844332986, 0.86816902826881492]),
        ([1, 2], 298.15, 8.0e6, 0.50, 0.03,
            [0.99261692620723663, 0.87639600879985691]),
        ([1, 2], 298.15, 8.0e6, 0.75, 0.03,
            [0.98428009751892209, 0.8886797414182882]),
        ([2, 3], 423.15, 2.0e6, 0.50, 0.0,
            [1.0040696264200901, 0.90671171562744468]),
        ([2, 3], 423.15, 8.0e6, 0.25, 0.0,
            [1.137034581456116, 0.63532219578890803])
    ]
    for (indices, T, P, x1, interaction, expected) in fixtures
        p = parameters(indices, interaction)
        result = state(T, P, [x1, 1.0 - x1], p)
        @test result.converged
        if result.converged
            for k in 1:2
                @test abs(result.phi[k] - expected[k]) <=
                    0.001 * abs(expected[k]) + 1.0e-5
            end
        end
    end
end

@testset "Supplied binary bubble reference" begin
    fixtures = [
        ([1, 2], 110.0, 0.20, 0.03, 472579.46698263625,
            0.8243041722003566, 26193.127074656597, 566.9511016425299),
        ([1, 2], 110.0, 0.50, 0.03, 852398.2826599112,
            0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        ([1, 2], 110.0, 0.80, 0.03, 1181814.649573612,
            0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        ([2, 3], 230.0, 0.20, 0.0, 1896717.7223157017,
            0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        ([2, 3], 230.0, 0.50, 0.0, 4772200.340716228,
            0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        ([2, 3], 230.0, 0.65, 0.0, 6287002.442730186,
            0.9527438055981285, 15545.320036513773, 5413.734386659328),
        ([3, 4], 320.0, 0.20, 0.0, 303604.0263022044,
            0.8587860522549415, 7852.118129114919, 120.03412025846812),
        ([3, 4], 320.0, 0.50, 0.0, 730617.8159013254,
            0.956006051786532, 8788.39269658902, 307.0783460380258),
        ([3, 4], 320.0, 0.80, 0.0, 1219911.885996888,
            0.9865035641696666, 9816.185787641556, 557.6382807353906)
    ]
    for (indices, T, x1, interaction, P, y1, rl, rv) in fixtures
        p = parameters(indices, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mw, p.kij)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
            @test all(v -> v > 0.0, result.y_vapor)
            @test abs(result.rho_liquid_mol_m3 - rl) <= 0.005 * rl + 0.1
            @test abs(result.rho_vapor_mol_m3 - rv) <= 0.005 * rv + 0.1
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            liquid = state(T, result.P_Pa, x, p, "liquid")
            vapor = state(T, result.P_Pa, result.y_vapor, p, "vapor")
            @test liquid.converged && vapor.converged
            if liquid.converged && vapor.converged
                residual = log.(x) .+ liquid.lnphi .-
                    log.(result.y_vapor) .- vapor.lnphi
                @test maximum(abs.(residual)) < 1.0e-6
            end
        end
    end
end

@testset "Thermodynamic identities and parameterization" begin
    p = (
        m=[1.17, 2.41], sigma=[3.31, 3.89],
        epsilon=[113.7, 224.2], mw=[25.7, 62.3],
        kij=[0.0 0.017; 0.017 0.0]
    )
    T, P, x = 357.4, 4.7e6, [0.37, 0.63]
    result = state(T, P, x, p)
    @test result.converged
    if result.converged
        rho = result.rho_mol_m3
        h = rho * 1.0e-4
        plus = pressure(T, rho + h, x, p)
        minus = pressure(T, rho - h, x, p)
        dA = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h)
        @test isapprox(result.Z, 1.0 + rho * dA / (R * T); rtol=1.0e-6)
        @test isapprox(result.Gres_J_mol,
            R * T * sum(x .* result.lnphi); atol=1.0e-8, rtol=1.0e-10)
        @test isapprox(result.Gres_J_mol,
            result.Hres_J_mol - T * result.Sres_PT_J_mol_K; atol=1.0e-8)
        @test isapprox(result.Sres_PT_J_mol_K - result.Sres_J_mol_K,
            R * log(result.Z); atol=1.0e-12)

        permuted = (
            m=reverse(p.m), sigma=reverse(p.sigma),
            epsilon=reverse(p.epsilon), mw=reverse(p.mw),
            kij=p.kij[[2, 1], [2, 1]]
        )
        other = state(T, P, reverse(x), permuted)
        @test other.converged
        if other.converged
            @test isapprox(other.rho_mol_m3, rho; rtol=1.0e-10)
            @test isapprox(other.phi, reverse(result.phi); rtol=1.0e-10)
        end
    end

    zero = pressure(T, 0.0, x, p)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = state(T, 1.0, x, p, "vapor")
    @test dilute.converged
    if dilute.converged
        @test abs(dilute.Z - 1.0) < 1.0e-5
        @test maximum(abs.(dilute.lnphi)) < 1.0e-5
    end

    pure = parameters([2])
    saturation = bubble_point(150.0, [1.0],
        pure.m, pure.sigma, pure.epsilon, pure.mw, pure.kij)
    @test saturation.converged
    if saturation.converged
        liquid = state(150.0, saturation.P_Pa, [1.0], pure, "liquid")
        vapor = state(150.0, saturation.P_Pa, [1.0], pure, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test liquid.rho_mol_m3 > vapor.rho_mol_m3
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 1.0e-7
        end
    end
end

@testset "Input validation" begin
    p = parameters([1, 2], 0.03)
    @test_throws ArgumentError state(0.0, 1.0e5, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, -1.0, [0.5, 0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.4, 0.4], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [-0.1, 1.1], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5, 0.5], p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.5, 0.5], p.m, p.sigma, p.epsilon,
        [0.0 0.01; 0.03 0.0])
    @test_throws ArgumentError pressure(300.0, -1.0, [0.5, 0.5], p)
end