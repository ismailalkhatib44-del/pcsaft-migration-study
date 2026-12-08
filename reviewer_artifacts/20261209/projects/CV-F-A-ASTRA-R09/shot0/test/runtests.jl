using Test
using PCSAFT

const masses = [28.0134, 16.0425, 44.0956, 86.1754]
const segments = [1.2414, 1.0000, 2.0020, 3.0576]
const diameters = [3.2992, 3.7039, 3.6184, 3.7983]
const energies = [89.223, 150.030, 208.110, 236.770]

function inputs(ids, x1, interaction)
    n = length(ids)
    x = n == 1 ? [1.0] : [x1, 1.0 - x1]
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return (
        x=x, m=segments[ids], s=diameters[ids], e=energies[ids],
        mw=masses[ids], k=k
    )
end

# Supplied rounded reference data, used only in this test file.
# T(K), P(bar), component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const public_states = [
    (298.15, 10.0, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, [1, 2], 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, [1, 2], 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, [1, 2], 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, [1, 2], 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, [2, 3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, [2, 3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, [2, 3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, [2, 3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, [3, 4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, [3, 4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, [3, 4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, [3, 4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

states = Any[]
@testset "Public homogeneous states" begin
    for row in public_states
        T, bar, ids, x1, interaction, rho, Z, A, H, S = row
        p = inputs(ids, x1, interaction)
        s = evaluate_state(
            T, bar * 1e5, p.x, p.m, p.s, p.e, p.mw, p.k, "stable"
        )
        push!(states, s)
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=4e-4, atol=0.03)
        @test isapprox(s.Z, Z; rtol=1e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=0.1)
        @test isapprox(s.Hres_J_mol, H; rtol=1e-3, atol=0.15)
        @test isapprox(s.Sres_J_mol_K, S; rtol=2e-3, atol=0.015)
        fixed = evaluate_pressure(
            T, s.rho_mol_m3, p.x, p.m, p.s, p.e, p.k
        )
        @test fixed.converged
        @test isapprox(fixed.P_Pa, bar * 1e5; rtol=1e-7)
        @test isapprox(
            s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
            s.Gres_TP_J_mol; rtol=1e-10, atol=1e-8
        )
        @test isapprox(
            sum(p.x .* s.lnphi),
            s.Gres_TP_J_mol / (R * T); rtol=1e-10, atol=1e-11
        )
    end
end

@testset "Public fugacity coefficients" begin
    references = [
        (9, 0.99638409300051378, 0.96594491322778897),
        (10, 1.0085434844332986, 0.86816902826881492),
        (11, 0.99261692620723663, 0.87639600879985691),
        (12, 0.98428009751892209, 0.8886797414182882),
        (13, 1.0040696264200901, 0.90671171562744468),
        (14, 1.137034581456116, 0.63532219578890803)
    ]
    for (index, phi1, phi2) in references
        phi = exp.(states[index].lnphi)
        @test isapprox(phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(phi[2], phi2; rtol=0.001, atol=1e-5)
    end
end

@testset "Helmholtz consistency and limits" begin
    p = inputs([1, 2], 0.37, 0.03)
    T, rho = 245.0, 1800.0
    h = rho * 1e-4
    center = evaluate_pressure(T, rho, p.x, p.m, p.s, p.e, p.k)
    upper = evaluate_pressure(T, rho + h, p.x, p.m, p.s, p.e, p.k)
    lower = evaluate_pressure(T, rho - h, p.x, p.m, p.s, p.e, p.k)
    derivative = (upper.Ares_J_mol - lower.Ares_J_mol) / (2h)
    @test isapprox(center.Z - 1, rho * derivative / (R * T); rtol=2e-6, atol=1e-8)

    ideal = evaluate_pressure(T, 0.0, p.x, p.m, p.s, p.e, p.k)
    @test ideal.converged
    @test ideal.Z == 1.0
    @test ideal.P_Pa == 0.0
    @test ideal.Ares_J_mol == 0.0

    perm = [2, 1]
    reordered = evaluate_pressure(
        T, rho, p.x[perm], p.m[perm], p.s[perm], p.e[perm], p.k[perm, perm]
    )
    @test isapprox(center.Z, reordered.Z; rtol=1e-13)
    @test isapprox(center.Ares_J_mol, reordered.Ares_J_mol; rtol=1e-13)
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1)
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.3, 0.3], [1.0, 2.0], [3.7, 3.8],
        [150.0, 210.0], zeros(2, 2)
    )
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 10.0, [1.0], [1.0], [3.7, 3.8], [150.0], zeros(1, 1)
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 210.0], [0.0 0.03; 0.02 0.0]
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable"
    )
end

@testset "Public bubble points" begin
    # T, component indices, x1, kij, P, y1, rhoL, rhoV.
    references = [
        (110.0, [1, 2], 0.20, 0.03, 472579.46698263625, 0.8243041722003566, 26193.127074656597, 566.9511016425299),
        (110.0, [1, 2], 0.50, 0.03, 852398.2826599112, 0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        (110.0, [1, 2], 0.80, 0.03, 1181814.649573612, 0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        (230.0, [2, 3], 0.20, 0.0, 1896717.7223157017, 0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        (230.0, [2, 3], 0.50, 0.0, 4772200.340716228, 0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        (230.0, [2, 3], 0.65, 0.0, 6287002.442730186, 0.9527438055981285, 15545.320036513773, 5413.734386659328),
        (320.0, [3, 4], 0.20, 0.0, 303604.0263022044, 0.8587860522549415, 7852.118129114919, 120.03412025846812),
        (320.0, [3, 4], 0.50, 0.0, 730617.8159013254, 0.956006051786532, 8788.39269658902, 307.0783460380258),
        (320.0, [3, 4], 0.80, 0.0, 1219911.885996888, 0.9865035641696666, 9816.185787641556, 557.6382807353906)
    ]
    for (T, ids, x1, interaction, P, y1, rhoL, rhoV) in references
        p = inputs(ids, x1, interaction)
        b = bubble_point(T, p.x, p.m, p.s, p.e, p.mw, p.k)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, P; rtol=0.005, atol=1000.0)
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test isapprox(b.rho_liquid_mol_m3, rhoL; rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, rhoV; rtol=0.005, atol=0.1)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0

            l = evaluate_state(T, b.P_Pa, p.x, p.m, p.s, p.e, p.mw, p.k, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, p.m, p.s, p.e, p.mw, p.k, "vapor")
            @test l.converged && v.converged
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-6)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-6)
            mismatch = log.(p.x) + l.lnphi - log.(b.y_vapor) - v.lnphi
            @test maximum(abs, mismatch) < 1e-6
        end
    end
end