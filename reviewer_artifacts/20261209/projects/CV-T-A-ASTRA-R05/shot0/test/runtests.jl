using Test
using TitanPCSAFT

const MM = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function inputs(ids, x1, k)
    x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
    kij = length(ids) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return (x, MM[ids], SS[ids], EE[ids], MW[ids], kij)
end

# Supplied public references are validation data only.
# (component indices, T, pressure, x1, kij, density, Z, Ares, Hres, Sres)
const REFERENCE = [
    ([1], 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public density and caloric references" begin
    for (ids, T, P, x1, k, rho, z, a, h, s) in REFERENCE
        x, m, sigma, epsilon, mass, kij = inputs(ids, x1, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-4, atol=0.02)
        @test isapprox(state.Z, z; atol=8e-5)
        @test isapprox(state.Ares_J_mol, a; rtol=5e-4, atol=0.01)
        @test isapprox(state.Hres_J_mol, h; rtol=0.003, atol=0.03)
        @test isapprox(state.Sres_J_mol_K, s; rtol=0.003, atol=0.002)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(pressure.P_Pa, P; rtol=3e-9, atol=1e-5)
    end
end

@testset "Public fugacity references" begin
    refs = [
        (9, [0.99638409300051378, 0.96594491322778897]),
        (10, [1.0085434844332986, 0.86816902826881492]),
        (11, [0.99261692620723663, 0.87639600879985691]),
        (12, [0.98428009751892209, 0.8886797414182882]),
        (13, [1.0040696264200901, 0.90671171562744468]),
        (14, [1.137034581456116, 0.63532219578890803]),
    ]
    for (index, expected) in refs
        ids, T, P, x1, k = REFERENCE[index][1:5]
        x, m, sigma, epsilon, mass, kij = inputs(ids, x1, k)
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        for i in 1:2
            @test abs(exp(state.lnphi[i]) - expected[i]) <= 0.001 * expected[i] + 1e-5
        end
    end
end

@testset "Thermodynamic identities and validation" begin
    x, m, sigma, epsilon, mass, kij = inputs([1, 2], 0.35, 0.03)
    T, P = 298.15, 5e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = s.rho_mol_m3
    dr = rho * 1e-5
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(1 + rho * (ap - am) / (2dr * R * T), s.Z; rtol=2e-7)
    dT = T * 1e-5
    am = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    ap = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    @test isapprox(-(ap - am) / (2dT), s.Sres_J_mol_K; rtol=2e-7)
    @test isapprox(s.Hres_J_mol,
        s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1); atol=1e-9)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T); atol=1e-12)

    # Differentiate total residual energy with respect to component moles,
    # holding volume fixed. This independently checks the chemical potential.
    dn = 1e-6
    for i in 1:2
        nplus, nminus = copy(x), copy(x)
        nplus[i] += dn
        nminus[i] -= dn
        np, nm = sum(nplus), sum(nminus)
        ap = np * evaluate_pressure(T, rho * np, nplus ./ np,
            m, sigma, epsilon, kij).Ares_J_mol
        am = nm * evaluate_pressure(T, rho * nm, nminus ./ nm,
            m, sigma, epsilon, kij).Ares_J_mol
        @test isapprox((ap - am) / (2dn * R * T),
            s.lnphi[i] + log(s.Z); rtol=2e-7, atol=1e-8)
    end
    z = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test z.P_Pa == 0 && z.Z == 1 && z.Ares_J_mol == 0
    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])

    order = [2, 1]
    reversed = evaluate_state(T, P, x[order], m[order], sigma[order],
        epsilon[order], mass[order], kij[order, order], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(reversed.lnphi[order], s.lnphi; rtol=1e-9, atol=1e-11)
end

@testset "Public binary bubble points" begin
    refs = [
        ([1,2], 110.0, 0.2, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
        ([1,2], 110.0, 0.5, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        ([1,2], 110.0, 0.8, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        ([2,3], 230.0, 0.2, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        ([2,3], 230.0, 0.5, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        ([2,3], 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
        ([3,4], 320.0, 0.2, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
        ([3,4], 320.0, 0.5, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
        ([3,4], 320.0, 0.8, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906),
    ]
    for (ids, T, x1, k, P, y1, rhol, rhov) in refs
        x, m, sigma, epsilon, mass, kij = inputs(ids, x1, k)
        b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005P + 1000
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3 - rhol) <= 0.005rhol + 0.1
            @test abs(b.rho_vapor_mol_m3 - rhov) <= 0.005rhov + 0.1
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test maximum(abs.(b.fugacity_log_residual)) < 2e-8
            l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
            @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-7
        end
    end
end