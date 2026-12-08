using Test
using PCSAFT

const COMPONENTS = Dict(
    :N2 => (m=1.2414, s=3.2992, e=89.223, mw=28.0134),
    :CH4 => (m=1.0, s=3.7039, e=150.03, mw=16.0425),
    :propane => (m=2.0020, s=3.6184, e=208.11, mw=44.0956),
    :hexane => (m=3.0576, s=3.7983, e=236.77, mw=86.1754),
)

function inputs(names, interaction=0.0)
    components = [COMPONENTS[name] for name in names]
    m = [c.m for c in components]
    s = [c.s for c in components]
    e = [c.e for c in components]
    mw = [c.mw for c in components]
    n = length(names)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    return m, s, e, mw, kij
end

# T in K; pressure in bar; expected density, total Z, Ares, Hres,
# and fixed-density residual entropy from the supplied public table.
const STATES = [
    ((:N2,), 298.15, 10.0, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((:N2,), 298.15, 100.0, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((:CH4,), 298.15, 10.0, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((:CH4,), 298.15, 100.0, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((:propane,), 423.15, 10.0, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((:propane,), 423.15, 100.0, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((:hexane,), 548.15, 10.0, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((:hexane,), 548.15, 100.0, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((:N2, :CH4), 298.15, 20.0, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((:N2, :CH4), 298.15, 80.0, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((:N2, :CH4), 298.15, 80.0, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((:N2, :CH4), 298.15, 80.0, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((:CH4, :propane), 423.15, 20.0, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((:CH4, :propane), 423.15, 80.0, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((:CH4, :propane), 423.15, 80.0, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((:CH4, :propane), 423.15, 80.0, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((:propane, :hexane), 548.15, 20.0, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((:propane, :hexane), 548.15, 80.0, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((:propane, :hexane), 548.15, 80.0, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((:propane, :hexane), 548.15, 80.0, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public homogeneous states" begin
    for (names, T, pbar, x1, interaction, rho, Z, A, H, S) in STATES
        m, sigma, epsilon, mw, kij = inputs(names, interaction)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        result = evaluate_state(
            T, pbar * 1.0e5, x, m, sigma, epsilon, mw, kij, "stable",
        )
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, rho; rtol=0.001, atol=0.02)
            @test isapprox(result.Z, Z; rtol=0.0002, atol=0.00005)
            @test isapprox(result.Ares_J_mol, A; rtol=0.002, atol=0.02)
            @test isapprox(result.Hres_J_mol, H; rtol=0.002, atol=0.05)
            @test isapprox(result.Sres_J_mol_K, S; rtol=0.002, atol=0.002)
            fixed = evaluate_pressure(
                T, result.rho_mol_m3, x, m, sigma, epsilon, kij,
            )
            @test fixed.converged
            @test isapprox(fixed.P_Pa, pbar * 1.0e5; rtol=1.0e-8)
            @test isapprox(
                result.Hres_J_mol,
                result.Ares_J_mol + T * result.Sres_J_mol_K +
                R * T * (result.Z - 1.0);
                rtol=1.0e-12, atol=1.0e-8,
            )
            @test isapprox(
                result.Gres_J_mol,
                result.Hres_J_mol - T * result.Sres_TP_J_mol_K;
                rtol=1.0e-12, atol=1.0e-8,
            )
            @test isapprox(
                sum(x .* result.lnphi), result.Gres_J_mol / (R * T);
                rtol=1.0e-11, atol=1.0e-12,
            )
        end
    end
end

const FUGACITY = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
]

@testset "Public component fugacity coefficients" begin
    for (index, phi1, phi2) in FUGACITY
        names, T, pbar, x1, interaction = STATES[index][1:5]
        m, sigma, epsilon, mw, kij = inputs(names, interaction)
        result = evaluate_state(
            T, pbar * 1.0e5, [x1, 1.0 - x1],
            m, sigma, epsilon, mw, kij, "stable",
        )
        @test result.converged
        if result.converged
            @test abs(result.phi[1] - phi1) <= 0.001 * phi1 + 1.0e-5
            @test abs(result.phi[2] - phi2) <= 0.001 * phi2 + 1.0e-5
        end
    end
end

# Names, T, x1, kij, pressure, y1, liquid density, vapor density.
const BUBBLES = [
    ((:N2, :CH4), 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((:N2, :CH4), 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((:N2, :CH4), 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((:CH4, :propane), 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((:CH4, :propane), 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((:CH4, :propane), 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((:propane, :hexane), 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((:propane, :hexane), 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((:propane, :hexane), 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
]

@testset "Public binary bubble points" begin
    for (names, T, x1, interaction, P, y1, rhoL, rhoV) in BUBBLES
        m, sigma, epsilon, mw, kij = inputs(names, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, m, sigma, epsilon, mw, kij)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
            @test abs(result.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(result.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0

            liquid = evaluate_pressure(
                T, result.rho_liquid_mol_m3, x, m, sigma, epsilon, kij,
            )
            vapor = evaluate_pressure(
                T, result.rho_vapor_mol_m3, result.y_vapor,
                m, sigma, epsilon, kij,
            )
            @test isapprox(liquid.P_Pa, result.P_Pa; rtol=1.0e-7)
            @test isapprox(vapor.P_Pa, result.P_Pa; rtol=1.0e-7)
            mismatch = log.(x) + result.lnphi_liquid -
                       log.(result.y_vapor) - result.lnphi_vapor
            @test maximum(abs, mismatch) <= 1.0e-7
        end
    end
end

@testset "Limits, normalization, and validation" begin
    m, sigma, epsilon, mw, kij = inputs((:CH4,))
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-8, [1.0], m, sigma, epsilon, kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-10)

    m, sigma, epsilon, mw, kij = inputs((:N2, :CH4), 0.03)
    normal = evaluate_state(
        298.15, 2.0e6, [0.5, 0.5], m, sigma, epsilon, mw, kij, "stable",
    )
    scaled = evaluate_state(
        298.15, 2.0e6, [2.0, 2.0], m, sigma, epsilon, mw, kij, "stable",
    )
    @test normal.converged && scaled.converged
    @test normal.rho_mol_m3 == scaled.rho_mol_m3
    @test normal.lnphi == scaled.lnphi

    @test_throws ArgumentError evaluate_pressure(
        0.0, 1000.0, [0.5, 0.5], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [-0.1, 1.1], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.0, 0.0], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [1.0], m, sigma, epsilon, kij,
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.5, 0.5], m, sigma, epsilon, [0.0 0.1; 0.2 0.0],
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [0.5, 0.5], m, sigma, epsilon, mw, kij, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.5, 0.5], m, sigma, epsilon, mw, kij, "unknown",
    )
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, [0.5, 0.5], m, sigma, epsilon, kij,
    )
end