using Test
using PCSAFT

const MS = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.03, 208.11, 236.77]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

function interactions(indices)
    k = zeros(length(indices), length(indices))
    if indices == [1, 2]
        k[1, 2] = k[2, 1] = 0.03
    end
    return k
end

function state(T, P, x, indices, phase="stable")
    return evaluate_state(T, P, x, MS[indices], SIGMA[indices],
                          EPSILON[indices], MASS[indices],
                          interactions(indices), phase)
end

@testset "Input validation and ideal limit" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], [16.0],
        zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.03; 0.02 0.0])
    p = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0],
                          zeros(1, 1))
    @test p.converged
    @test p.P_Pa == 0
    @test p.Z == 1
    @test p.Ares_J_mol == 0
end

@testset "Thermodynamic consistency" begin
    R = 8.31446261815324
    T = 300.0
    rho = 1500.0
    x = [0.4, 0.6]
    ids = [2, 3]
    k = interactions(ids)
    pressure(t, d) = evaluate_pressure(
        t, d, x, MS[ids], SIGMA[ids], EPSILON[ids], k)
    p = pressure(T, rho)
    dr = rho * 1e-5
    dA_dr = (pressure(T, rho + dr).Ares_J_mol -
             pressure(T, rho - dr).Ares_J_mol) / (2 * dr)
    @test isapprox(p.Z - 1, rho * dA_dr / (R * T);
                   rtol=2e-7, atol=2e-9)
    s = state(T, p.P_Pa, x, ids, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol=1e-8)
    dT = T * 1e-5
    # Differentiate reduced a, at fixed molar density.
    da_dT = (pressure(T + dT, rho).Ares_J_mol / (R * (T + dT)) -
             pressure(T - dT, rho).Ares_J_mol / (R * (T - dT))) / (2 * dT)
    expected_H = R * T * (-T * da_dT + p.Z - 1)
    @test isapprox(s.Hres_J_mol, expected_H; rtol=2e-7, atol=1e-5)
    @test isapprox(s.Sres_TP_J_mol_K - s.Sres_J_mol_K,
                   R * log(s.Z); atol=1e-10)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - T * s.Sres_TP_J_mol_K; atol=1e-8)
    @test isapprox(s.Gres_J_mol / (R * T),
                   sum(x .* s.lnphi); atol=1e-10)
    reversed = evaluate_state(
        T, p.P_Pa, reverse(x), reverse(MS[ids]), reverse(SIGMA[ids]),
        reverse(EPSILON[ids]), reverse(MASS[ids]), k[2:-1:1, 2:-1:1],
        "vapor")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol=1e-9)
    @test isapprox(reversed.phi, reverse(s.phi); rtol=1e-9)
end

# These rounded development rows are validation data only. The library does
# not import this file or select behavior using component names or case IDs.
const CASES = [
    (298.15, 1e6, [1.0], [1]),
    (298.15, 1e7, [1.0], [1]),
    (298.15, 1e6, [1.0], [2]),
    (298.15, 1e7, [1.0], [2]),
    (423.15, 1e6, [1.0], [3]),
    (423.15, 1e7, [1.0], [3]),
    (548.15, 1e6, [1.0], [4]),
    (548.15, 1e7, [1.0], [4]),
    (298.15, 2e6, [0.50, 0.50], [1, 2]),
    (298.15, 8e6, [0.25, 0.75], [1, 2]),
    (298.15, 8e6, [0.50, 0.50], [1, 2]),
    (298.15, 8e6, [0.75, 0.25], [1, 2]),
    (423.15, 2e6, [0.50, 0.50], [2, 3]),
    (423.15, 8e6, [0.25, 0.75], [2, 3]),
    (423.15, 8e6, [0.50, 0.50], [2, 3]),
    (423.15, 8e6, [0.75, 0.25], [2, 3]),
    (548.15, 2e6, [0.50, 0.50], [3, 4]),
    (548.15, 8e6, [0.25, 0.75], [3, 4]),
    (548.15, 8e6, [0.50, 0.50], [3, 4]),
    (548.15, 8e6, [0.75, 0.25], [3, 4]),
]

# Columns: molar density, Z, Ares, Hres, entropy departure at equal T,V.
const EXPECTED = [
    404.64  0.9969  -7.9182     -68.22     -0.1768;
    4062.73 0.9929  -50.5755    -608.18    -1.8113;
    411.07  0.9813  -46.8815    -163.74    -0.2367;
    4815.90 0.8376  -478.8895   -1693.05   -2.7223;
    301.06  0.9441  -199.8159   -615.21    -0.5170;
    5864.61 0.4847  -2836.5004  -8681.56   -9.5284;
    243.31  0.9018  -462.6493   -1444.48   -0.9745;
    4475.52 0.4903  -5208.2323  -17111.90  -17.4778;
    822.09  0.9814  -47.8709    -216.35    -0.4103;
    3561.67 0.9061  -269.2326   -1067.81   -1.8976;
    3431.49 0.9405  -177.2957   -837.18    -1.7182;
    3333.73 0.9680  -103.8937   -651.16    -1.5698;
    596.37  0.9532  -169.1060   -580.44    -0.5830;
    3259.66 0.6976  -1287.0971  -4100.81   -4.1349;
    2751.76 0.8263  -706.2933   -2441.60   -2.6569;
    2483.84 0.9155  -339.8320   -1374.14   -1.7414;
    491.64  0.8926  -512.7661   -1676.75   -1.2304;
    3525.82 0.4978  -3623.4371  -11748.81  -10.6481;
    2820.63 0.6223  -2363.0848  -7785.79   -6.7525;
    2363.49 0.7427  -1472.5881  -5068.77   -4.4211;
]

@testset "Twenty public density and caloric references" begin
    for (i, (T, P, x, ids)) in enumerate(CASES)
        s = state(T, P, x, ids)
        @test s.converged
        @test isapprox(s.rho_mol_m3, EXPECTED[i, 1]; rtol=5e-4, atol=0.02)
        @test isapprox(s.Z, EXPECTED[i, 2]; rtol=5e-4, atol=7e-5)
        @test isapprox(s.Ares_J_mol, EXPECTED[i, 3]; rtol=2e-3, atol=0.03)
        @test isapprox(s.Hres_J_mol, EXPECTED[i, 4]; rtol=2e-3, atol=0.05)
        @test isapprox(s.Sres_J_mol_K, EXPECTED[i, 5]; rtol=3e-3, atol=0.003)
        @test abs(s.pressure_residual) < 1e-8
        p = evaluate_pressure(T, s.rho_mol_m3, x, MS[ids], SIGMA[ids],
                              EPSILON[ids], interactions(ids))
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-8)
        @test isapprox(p.Ares_J_mol, s.Ares_J_mol; atol=1e-8)
    end
end

const FUGACITY = [
    0.99638409300051378 0.96594491322778897;
    1.0085434844332986  0.86816902826881492;
    0.99261692620723663 0.87639600879985691;
    0.98428009751892209 0.8886797414182882;
    1.0040696264200901  0.90671171562744468;
    1.137034581456116   0.63532219578890803;
]

@testset "Public mixture fugacities" begin
    for j in 1:6
        T, P, x, ids = CASES[j + 8]
        s = state(T, P, x, ids)
        @test s.converged
        for c in 1:2
            @test abs(s.phi[c] - FUGACITY[j, c]) <=
                  0.001 * FUGACITY[j, c] + 1e-5
        end
    end
end

const BUBBLES = [
    (110.0, [1, 2], 0.20, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    (110.0, [1, 2], 0.50, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    (110.0, [1, 2], 0.80, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    (230.0, [2, 3], 0.20, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    (230.0, [2, 3], 0.50, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    (230.0, [2, 3], 0.65, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    (320.0, [3, 4], 0.20, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    (320.0, [3, 4], 0.50, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    (320.0, [3, 4], 0.80, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906),
]

@testset "Public binary bubble points" begin
    for (T, ids, x1, Pref, yref, rhoLref, rhoVref) in BUBBLES
        x = [x1, 1 - x1]
        b = bubble_point(T, x, MS[ids], SIGMA[ids], EPSILON[ids],
                         MASS[ids], interactions(ids))
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - Pref) <= 0.005 * Pref + 1000
            @test abs(b.y_vapor[1] - yref) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhoLref) <= 0.005 * rhoLref + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhoVref) <= 0.005 * rhoVref + 0.1
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            liquid = state(T, b.P_Pa, x, ids, "liquid")
            vapor = state(T, b.P_Pa, b.y_vapor, ids, "vapor")
            @test liquid.converged && vapor.converged
            @test maximum(abs.(log.(x) + liquid.lnphi -
                               log.(b.y_vapor) - vapor.lnphi)) < 1e-6
        end
    end
end