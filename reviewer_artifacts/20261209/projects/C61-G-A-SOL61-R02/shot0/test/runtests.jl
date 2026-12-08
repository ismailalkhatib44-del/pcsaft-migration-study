using Test
using PCSAFT

const PARAMS = (
    N2=(m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    CH4=(m=1.0, sigma=3.7039, epsilon=150.03, mass=16.0425),
    propane=(m=2.0020, sigma=3.6184, epsilon=208.11, mass=44.0956),
    hexane=(m=3.0576, sigma=3.7983, epsilon=236.77, mass=86.1754),
)

function parameters(names, interaction=0.0)
    values = [getproperty(PARAMS, name) for name in names]
    n = length(values)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = interaction
        kij[2, 1] = interaction
    end
    (m=[p.m for p in values], sigma=[p.sigma for p in values],
     epsilon=[p.epsilon for p in values], mass=[p.mass for p in values],
     kij=kij)
end

function state(T, P, x, p, phase="stable")
    evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, p.kij, phase)
end

function pressure(T, rho, x, p)
    evaluate_pressure(T, rho, x, p.m, p.sigma, p.epsilon, p.kij)
end

@testset "Validation and ideal limit" begin
    p = parameters((:CH4,))
    @test_throws ArgumentError state(0.0, 1.0e5, [1.0], p)
    @test_throws ArgumentError state(300.0, 0.0, [1.0], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [0.5], p)
    @test_throws ArgumentError state(300.0, 1.0e5, [1.0], p, "unknown")
    @test_throws ArgumentError pressure(300.0, -1.0, [1.0], p)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.4, 0.6], [1.0, 2.0], [3.7, 3.6],
        [150.0, 210.0], [0.0 0.1; 0.2 0.0])
    zero = pressure(300.0, 0.0, [1.0], p)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = state(300.0, 0.1, [1.0], p)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-7)
    @test isapprox(dilute.phi[1], 1.0; atol=1.0e-7)
end

# Public observations are validation data only. They do not enter the model.
const PUBLIC_STATES = (
    ((:N2,), 298.15, 1.0e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((:N2,), 298.15, 1.0e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((:CH4,), 298.15, 1.0e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((:CH4,), 298.15, 1.0e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((:propane,), 423.15, 1.0e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((:propane,), 423.15, 1.0e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((:hexane,), 548.15, 1.0e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((:hexane,), 548.15, 1.0e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((:N2, :CH4), 298.15, 2.0e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((:N2, :CH4), 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((:N2, :CH4), 298.15, 8.0e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((:N2, :CH4), 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((:CH4, :propane), 423.15, 2.0e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((:CH4, :propane), 423.15, 8.0e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((:CH4, :propane), 423.15, 8.0e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((:CH4, :propane), 423.15, 8.0e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((:propane, :hexane), 548.15, 2.0e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((:propane, :hexane), 548.15, 8.0e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((:propane, :hexane), 548.15, 8.0e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((:propane, :hexane), 548.15, 8.0e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Twenty public density and caloric observations" begin
    for row in PUBLIC_STATES
        names, T, P, x1, interaction, rho, Z, A, H, S = row
        p = parameters(names, interaction)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        result = state(T, P, x, p)
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, rho; rtol=6.0e-4, atol=0.03)
            @test isapprox(result.Z, Z; rtol=6.0e-4, atol=1.0e-4)
            @test isapprox(result.Ares_J_mol, A; rtol=1.0e-3, atol=0.02)
            @test isapprox(result.Hres_J_mol, H; rtol=1.0e-3, atol=0.2)
            @test isapprox(result.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.003)
            fixed = pressure(T, result.rho_mol_m3, x, p)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=1.0e-8)
            @test isapprox(P, result.rho_mol_m3 * R * T * result.Z; rtol=1.0e-8)
            @test isapprox(result.Gres_J_mol,
                           result.Hres_J_mol - T * result.Sres_TP_J_mol_K;
                           atol=1.0e-7)
            @test isapprox(result.Gres_J_mol,
                           R * T * sum(x .* result.lnphi); atol=1.0e-7)
            @test isapprox(result.Hres_J_mol - R * T * (result.Z - 1.0) -
                           result.Ares_J_mol, T * result.Sres_J_mol_K;
                           atol=1.0e-7)
        end
    end
end

const FUGACITY_ROWS = (
    ((:N2, :CH4), 298.15, 2.0e6, 0.5, 0.03, 0.99638409300051378, 0.96594491322778897),
    ((:N2, :CH4), 298.15, 8.0e6, 0.25, 0.03, 1.0085434844332986, 0.86816902826881492),
    ((:N2, :CH4), 298.15, 8.0e6, 0.5, 0.03, 0.99261692620723663, 0.87639600879985691),
    ((:N2, :CH4), 298.15, 8.0e6, 0.75, 0.03, 0.98428009751892209, 0.8886797414182882),
    ((:CH4, :propane), 423.15, 2.0e6, 0.5, 0.0, 1.0040696264200901, 0.90671171562744468),
    ((:CH4, :propane), 423.15, 8.0e6, 0.25, 0.0, 1.137034581456116, 0.63532219578890803),
)

@testset "Public fugacity observations" begin
    for (names, T, P, x1, interaction, phi1, phi2) in FUGACITY_ROWS
        p = parameters(names, interaction)
        result = state(T, P, [x1, 1.0 - x1], p)
        @test result.converged
        if result.converged
            @test isapprox(result.phi[1], phi1; rtol=0.001, atol=1.0e-5)
            @test isapprox(result.phi[2], phi2; rtol=0.001, atol=1.0e-5)
        end
    end
end

@testset "Independent derivatives and permutation invariance" begin
    p = parameters((:CH4, :propane))
    x = [0.37, 0.63]
    T, P = 350.0, 4.0e6
    result = state(T, P, x, p)
    @test result.converged
    if result.converged
        h = 0.001
        plus = pressure(T + h, result.rho_mol_m3, x, p)
        minus = pressure(T - h, result.rho_mol_m3, x, p)
        numerical_entropy = -(plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h)
        @test isapprox(numerical_entropy, result.Sres_J_mol_K;
                       rtol=1.0e-6, atol=1.0e-7)

        drho = result.rho_mol_m3 * 1.0e-5
        plusrho = pressure(T, result.rho_mol_m3 + drho, x, p)
        minusrho = pressure(T, result.rho_mol_m3 - drho, x, p)
        fixed = pressure(T, result.rho_mol_m3, x, p)
        numerical_slope = (plusrho.P_Pa - minusrho.P_Pa) / (2.0 * drho)
        @test isapprox(numerical_slope, fixed.dP_drho; rtol=1.0e-6)

        reverse_result = evaluate_state(T, P, reverse(x), reverse(p.m),
            reverse(p.sigma), reverse(p.epsilon), reverse(p.mass),
            p.kij[[2, 1], [2, 1]], "stable")
        @test reverse_result.converged
        @test isapprox(reverse_result.rho_mol_m3, result.rho_mol_m3; rtol=1.0e-10)
        @test isapprox(reverse_result.lnphi[1], result.lnphi[2]; atol=1.0e-9)
        @test isapprox(reverse_result.lnphi[2], result.lnphi[1]; atol=1.0e-9)
    end

    arbitrary = evaluate_state(410.0, 3.1e6, [0.31, 0.69],
        [1.17, 2.43], [3.21, 3.91], [121.4, 226.8],
        [23.7, 63.2], [0.0 -0.012; -0.012 0.0], "stable")
    @test arbitrary.converged
    @test all(isfinite, arbitrary.lnphi)
end

const BUBBLE_ROWS = (
    ((:N2, :CH4), 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((:N2, :CH4), 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((:N2, :CH4), 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((:CH4, :propane), 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((:CH4, :propane), 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((:CH4, :propane), 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((:propane, :hexane), 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((:propane, :hexane), 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((:propane, :hexane), 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
)

@testset "Nine public binary bubble observations" begin
    for (names, T, x1, interaction, P, y1, rhoL, rhoV) in BUBBLE_ROWS
        p = parameters(names, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, p.kij)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(result.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(result.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test isapprox(sum(result.y_vapor), 1.0; atol=1.0e-14)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            @test maximum(abs.(result.fugacity_log_residual)) <= 1.0e-8
            liquid = state(T, result.P_Pa, x, p, "liquid")
            vapor = state(T, result.P_Pa, result.y_vapor, p, "vapor")
            @test liquid.converged && vapor.converged
            if liquid.converged && vapor.converged
                equality = log.(x) .+ liquid.lnphi .-
                           log.(result.y_vapor) .- vapor.lnphi
                @test maximum(abs.(equality)) < 1.0e-7
            end
        end
    end
end

@testset "Pure bubble endpoint" begin
    p = parameters((:N2, :CH4), 0.03)
    result = bubble_point(110.0, [0.0, 1.0], p.m, p.sigma,
                          p.epsilon, p.mass, p.kij)
    @test result.converged
    if result.converged
        @test result.y_vapor == [0.0, 1.0]
        @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
        @test abs(result.fugacity_log_residual[2]) < 1.0e-8
    end
end