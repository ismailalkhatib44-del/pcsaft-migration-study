using Test
using PCSAFTFrozen

const PARAMS = (
    ([1.2414], [3.2992], [89.223], [28.0134]),
    ([1.0], [3.7039], [150.03], [16.0425]),
    ([2.0020], [3.6184], [208.11], [44.0956]),
    ([3.0576], [3.7983], [236.77], [86.1754]),
)

function pure_state(index, T, P; phase="stable")
    m, sigma, epsilon, mass = PARAMS[index]
    evaluate_state(T, P, [1.0], m, sigma, epsilon, mass, zeros(1, 1), phase)
end

function pair_parameters(first, second, interaction)
    p = PARAMS[first]
    q = PARAMS[second]
    return ([p[1][1], q[1][1]],
            [p[2][1], q[2][1]],
            [p[3][1], q[3][1]],
            [p[4][1], q[4][1]],
            [0.0 interaction; interaction 0.0])
end

@testset "Input validation and zero-density limit" begin
    m, sigma, epsilon, mass = PARAMS[2]
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, [1.0], m, sigma, epsilon, mass, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, sigma, epsilon, mass, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [0.5], m, sigma, epsilon, mass, zeros(1, 1), "stable")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0, 2.0], sigma, epsilon, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, zeros(1, 1))
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, zeros(1, 1))
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
end

# These rows are validation data only. The EOS source has no public case
# identifiers, property lookup tables, or compound-name dispatch.
const PUBLIC_DENSITY = [
    404.64, 4062.73, 411.07, 4815.90,
    301.06, 5864.61, 243.31, 4475.52,
    822.09, 3561.67, 3431.49, 3333.73,
    596.37, 3259.66, 2751.76, 2483.84,
    491.64, 3525.82, 2820.63, 2363.49,
]
const PUBLIC_Z = [
    0.9969, 0.9929, 0.9813, 0.8376,
    0.9441, 0.4847, 0.9018, 0.4903,
    0.9814, 0.9061, 0.9405, 0.9680,
    0.9532, 0.6976, 0.8263, 0.9155,
    0.8926, 0.4978, 0.6223, 0.7427,
]
const PUBLIC_A = [
    -7.9182, -50.5755, -46.8815, -478.8895,
    -199.8159, -2836.5004, -462.6493, -5208.2323,
    -47.8709, -269.2326, -177.2957, -103.8937,
    -169.1060, -1287.0971, -706.2933, -339.8320,
    -512.7661, -3623.4371, -2363.0848, -1472.5881,
]
const PUBLIC_H = [
    -68.22, -608.18, -163.74, -1693.05,
    -615.21, -8681.56, -1444.48, -17111.90,
    -216.35, -1067.81, -837.18, -651.16,
    -580.44, -4100.81, -2441.60, -1374.14,
    -1676.75, -11748.81, -7785.79, -5068.77,
]
const PUBLIC_S = [
    -0.1768, -1.8113, -0.2367, -2.7223,
    -0.5170, -9.5284, -0.9745, -17.4778,
    -0.4103, -1.8976, -1.7182, -1.5698,
    -0.5830, -4.1349, -2.6569, -1.7414,
    -1.2304, -10.6481, -6.7525, -4.4211,
]

@testset "Frozen public density, Z, and caloric rows" begin
    states = Any[]
    temperatures = Float64[]
    for (index, T) in ((1, 298.15), (2, 298.15),
                       (3, 423.15), (4, 548.15))
        for P in (1e6, 1e7)
            push!(states, pure_state(index, T, P))
            push!(temperatures, T)
        end
    end
    for (first, second, T, interaction) in (
        (1, 2, 298.15, 0.03),
        (2, 3, 423.15, 0.0),
        (3, 4, 548.15, 0.0),
    )
        m, sigma, epsilon, mass, kij = pair_parameters(first, second, interaction)
        for (P, x1) in ((2e6, 0.5), (8e6, 0.25), (8e6, 0.5), (8e6, 0.75))
            push!(states, evaluate_state(
                T, P, [x1, 1 - x1], m, sigma, epsilon, mass, kij, "stable"))
            push!(temperatures, T)
        end
    end
    @test length(states) == 20
    for i in eachindex(states)
        s = states[i]
        T = temperatures[i]
        @test s.converged
        @test isapprox(s.rho_mol_m3, PUBLIC_DENSITY[i]; rtol=0.002, atol=0.02)
        @test isapprox(s.Z, PUBLIC_Z[i]; rtol=0.002, atol=6e-5)
        @test isapprox(s.Ares_J_mol, PUBLIC_A[i]; rtol=0.005, atol=0.2)
        @test isapprox(s.Hres_J_mol, PUBLIC_H[i]; rtol=0.005, atol=1.0)
        @test abs(s.Sres_J_mol_K - PUBLIC_S[i]) <=
              0.005 * abs(PUBLIC_S[i]) + 0.005
        @test s.pressure_residual < 1e-8
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z);
                       rtol=1e-12, atol=1e-12)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=1e-12, atol=1e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + R * T * (s.Z - 1);
                       rtol=1e-12, atol=1e-8)
    end
end

@testset "Frozen public fugacity rows" begin
    references = (
        (1, 2, 298.15, 2e6, 0.5, 0.03, 0.9963840930005138, 0.9659449132277890),
        (1, 2, 298.15, 8e6, 0.25, 0.03, 1.0085434844332986, 0.8681690282688149),
        (1, 2, 298.15, 8e6, 0.5, 0.03, 0.9926169262072366, 0.8763960087998569),
        (1, 2, 298.15, 8e6, 0.75, 0.03, 0.9842800975189221, 0.8886797414182882),
        (2, 3, 423.15, 2e6, 0.5, 0.0, 1.0040696264200901, 0.9067117156274447),
        (2, 3, 423.15, 8e6, 0.25, 0.0, 1.1370345814561160, 0.6353221957889080),
    )
    for (first, second, T, P, x1, interaction, phi1, phi2) in references
        m, sigma, epsilon, mass, kij = pair_parameters(first, second, interaction)
        s = evaluate_state(T, P, [x1, 1 - x1],
                           m, sigma, epsilon, mass, kij, "stable")
        @test s.converged
        phi = exp.(s.lnphi)
        @test abs(phi[1] - phi1) <= 0.001 * phi1 + 1e-5
        @test abs(phi[2] - phi2) <= 0.001 * phi2 + 1e-5
    end
end

@testset "Independent thermodynamic derivative checks" begin
    m, sigma, epsilon, mass, kij = pair_parameters(2, 3, 0.017)
    T = 350.0
    x = [0.4, 0.6]
    s = evaluate_state(T, 2e6, x, m, sigma, epsilon, mass, kij, "stable")
    @test s.converged
    n = s.rho_mol_m3

    p = evaluate_pressure(T, n, x, m, sigma, epsilon, kij)
    @test isapprox(p.P_Pa, 2e6; rtol=1e-8)
    dn = n * 1e-5
    pp = evaluate_pressure(T, n + dn, x, m, sigma, epsilon, kij)
    pm = evaluate_pressure(T, n - dn, x, m, sigma, epsilon, kij)
    @test isapprox((pp.P_Pa - pm.P_Pa) / (2 * dn),
                   p.dP_drho_Pa_m3_mol; rtol=2e-6)

    dT = 1e-3
    ap = evaluate_pressure(T + dT, n, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T - dT, n, x, m, sigma, epsilon, kij).Ares_J_mol
    entropy_at_volume = -(ap - am) / (2 * dT)
    @test isapprox(s.Sres_J_mol_K,
                   entropy_at_volume; rtol=2e-6, atol=2e-5)
    @test isapprox(s.Sres_TP_J_mol_K,
                   entropy_at_volume + R * log(s.Z); rtol=2e-6, atol=2e-5)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T * entropy_at_volume + R * T * (s.Z - 1);
                   rtol=2e-6, atol=0.02)

    # Differentiate extensive residual Helmholtz energy at fixed T,V.
    amount_step = 1e-5
    volume = 1 / n
    for k in 1:2
        amounts_plus = copy(x)
        amounts_minus = copy(x)
        amounts_plus[k] += amount_step
        amounts_minus[k] -= amount_step
        total_plus = sum(amounts_plus)
        total_minus = sum(amounts_minus)
        xp = amounts_plus / total_plus
        xm = amounts_minus / total_minus
        Ap = total_plus * evaluate_pressure(
            T, total_plus / volume, xp, m, sigma, epsilon, kij).Ares_J_mol
        Am = total_minus * evaluate_pressure(
            T, total_minus / volume, xm, m, sigma, epsilon, kij).Ares_J_mol
        lnphi_fd = (Ap - Am) / (2 * amount_step * R * T) - log(s.Z)
        @test isapprox(s.lnphi[k], lnphi_fd; rtol=2e-5, atol=2e-6)
    end

    permuted = evaluate_state(T, 2e6, reverse(x), reverse(m), reverse(sigma),
                              reverse(epsilon), reverse(mass),
                              kij[[2, 1], [2, 1]], "stable")
    @test permuted.converged
    @test isapprox(permuted.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(reverse(permuted.lnphi), s.lnphi; rtol=1e-9, atol=1e-10)
    @test isapprox(permuted.Sres_J_mol_K, s.Sres_J_mol_K;
                   rtol=1e-9, atol=1e-10)
end

@testset "Frozen binary bubble references" begin
    references = (
        (1, 2, 110.0, 0.2, 0.03, 472579.4669826363,
         0.8243041722003566, 26193.1270746566, 566.9511016425),
        (1, 2, 110.0, 0.5, 0.03, 852398.2826599112,
         0.9179732310657825, 25429.6197921733, 1104.2535359385),
        (1, 2, 110.0, 0.8, 0.03, 1181814.649573612,
         0.9631577839247548, 23920.7129016618, 1657.1571345689),
        (2, 3, 230.0, 0.2, 0.0, 1896717.7223157017,
         0.9344545956945454, 14056.4066321456, 1111.4098042330),
        (2, 3, 230.0, 0.5, 0.0, 4772200.340716228,
         0.9575369907804114, 15309.8913205435, 3442.9827935900),
        (2, 3, 230.0, 0.65, 0.0, 6287002.442730186,
         0.9527438055981285, 15545.3200365138, 5413.7343866593),
        (3, 4, 320.0, 0.2, 0.0, 303604.0263022044,
         0.8587860522549415, 7852.1181291149, 120.0341202585),
        (3, 4, 320.0, 0.5, 0.0, 730617.8159013254,
         0.9560060517865320, 8788.3926965890, 307.0783460380),
        (3, 4, 320.0, 0.8, 0.0, 1219911.885996888,
         0.9865035641696666, 9816.1857876416, 557.6382807354),
    )
    for (first, second, T, x1, interaction, P, y1, rhoL, rhoV) in references
        m, sigma, epsilon, mass, kij = pair_parameters(first, second, interaction)
        b = bubble_point(T, [x1, 1 - x1], m, sigma, epsilon, mass, kij)
        @test b.converged
        @test abs(b.P_Pa - P) <= 0.005 * P + 1000
        @test abs(b.y_vapor[1] - y1) <= 0.001
        @test abs(b.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
        @test abs(b.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
        @test b.fugacity_residual <= 2e-9
    end
end