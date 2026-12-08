using Test
using PCSAFT

# Public reference fixtures are used only for testing, never by the EOS.
const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(ids, interaction=0.0)
    m = [COMPONENTS[i].m for i in ids]
    s = [COMPONENTS[i].sigma for i in ids]
    e = [COMPONENTS[i].epsilon for i in ids]
    mw = [COMPONENTS[i].mass for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return m, s, e, mw, k
end

# ids, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres(T,rho)
const STATE_ROWS = [
    ((1,), 298.15, 1.0e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 2.0e6, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 8.0e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 8.0e6, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 8.0e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 2.0e6, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 8.0e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 8.0e6, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 8.0e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

const PHI_ROWS = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803)
]

const BUBBLE_ROWS = [
    ((1,2), 110.0, 0.20, 0.03, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    ((1,2), 110.0, 0.50, 0.03, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    ((1,2), 110.0, 0.80, 0.03, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    ((2,3), 230.0, 0.20, 0.0, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    ((2,3), 230.0, 0.50, 0.0, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    ((2,3), 230.0, 0.65, 0.0, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    ((3,4), 320.0, 0.20, 0.0, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    ((3,4), 320.0, 0.50, 0.0, 730617.8159013254, 0.9560060517865320,
     8788.39269658902, 307.0783460380258),
    ((3,4), 320.0, 0.80, 0.0, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Public homogeneous states" begin
    for row in STATE_ROWS
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        m, s, e, mw, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        result = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
        @test result.converged
        if result.converged
            @test isapprox(result.rho_mol_m3, rho; rtol=2e-4, atol=0.02)
            @test isapprox(result.Z, Z; rtol=2e-4, atol=6e-5)
            @test isapprox(result.Ares_J_mol, A; rtol=1e-3, atol=0.02)
            @test isapprox(result.Hres_J_mol, H; rtol=1e-3, atol=0.05)
            @test isapprox(result.Sres_J_mol_K, S; rtol=3e-3, atol=0.005)
            fixed = evaluate_pressure(T, result.rho_mol_m3, x, m, s, e, k)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=3e-9, atol=1e-4)
            @test isapprox(result.Gres_J_mol,
                           result.Hres_J_mol - T * result.Sres_TP_J_mol_K;
                           rtol=1e-10, atol=1e-8)
            @test isapprox(result.Gres_J_mol,
                           R * T * sum(x .* result.lnphi);
                           rtol=1e-10, atol=1e-8)
        end
    end
end

@testset "Public fugacity coefficients" begin
    for (index, p1, p2) in PHI_ROWS
        ids, T, P, x1, interaction = STATE_ROWS[index][1:5]
        m, s, e, mw, k = parameters(ids, interaction)
        result = evaluate_state(T, P, [x1, 1.0 - x1], m, s, e, mw, k, "stable")
        @test result.converged
        if result.converged
            @test abs(result.phi[1] - p1) <= 0.001 * abs(p1) + 1e-5
            @test abs(result.phi[2] - p2) <= 0.001 * abs(p2) + 1e-5
        end
    end
end

@testset "Public bubble points" begin
    for (ids, T, x1, interaction, P, y1, rhoL, rhoV) in BUBBLE_ROWS
        m, s, e, mw, k = parameters(ids, interaction)
        x = [x1, 1.0 - x1]
        result = bubble_point(T, x, m, s, e, mw, k)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(result.rho_liquid_mol_m3 - rhoL) <= 0.005 * rhoL + 0.1
            @test abs(result.rho_vapor_mol_m3 - rhoV) <= 0.005 * rhoV + 0.1
            @test isapprox(sum(result.y_vapor), 1.0; atol=1e-14)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0.0
            L = evaluate_state(T, result.P_Pa, x, m, s, e, mw, k, "liquid")
            V = evaluate_state(T, result.P_Pa, result.y_vapor,
                               m, s, e, mw, k, "vapor")
            @test L.converged && V.converged
            if L.converged && V.converged
                r = log.(x) .+ L.lnphi .- log.(result.y_vapor) .- V.lnphi
                @test maximum(abs, r) < 2e-7
            end
        end
    end
end

@testset "Thermodynamic derivatives and symmetry" begin
    m, s, e, mw, k = parameters((2, 3))
    x = [0.37, 0.63]
    T, rho = 410.0, 1700.0
    fixed = evaluate_pressure(T, rho, x, m, s, e, k)
    drho = rho * 1e-5
    ap = evaluate_pressure(T, rho + drho, x, m, s, e, k).Ares_J_mol / (R*T)
    am = evaluate_pressure(T, rho - drho, x, m, s, e, k).Ares_J_mol / (R*T)
    @test isapprox(fixed.Z, 1.0 + rho * (ap - am) / (2.0 * drho);
                   rtol=2e-7, atol=2e-8)
    state = evaluate_state(T, fixed.P_Pa, x, m, s, e, mw, k, "stable")
    @test state.converged
    if state.converged
        dt = T * 1e-5
        atp = evaluate_pressure(T + dt, state.rho_mol_m3, x, m, s, e, k)
        atm = evaluate_pressure(T - dt, state.rho_mol_m3, x, m, s, e, k)
        derivative = (atp.Ares_J_mol / (R * (T + dt)) -
                      atm.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
        predictedH = R * T * (-T * derivative + state.Z - 1.0)
        @test isapprox(predictedH, state.Hres_J_mol; rtol=2e-7, atol=1e-5)

        rev = [2, 1]
        permuted = evaluate_state(T, fixed.P_Pa, x[rev], m[rev], s[rev],
                                  e[rev], mw[rev], k[rev, rev], "stable")
        @test permuted.converged
        if permuted.converged
            @test isapprox(state.rho_mol_m3, permuted.rho_mol_m3; rtol=1e-10)
            @test isapprox(state.lnphi, permuted.lnphi[rev]; rtol=1e-9, atol=1e-10)
        end
    end
end

@testset "Limits and invalid inputs" begin
    m, s, e, mw, k = parameters((2,))
    dilute = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test dilute.converged
    @test dilute.P_Pa == 0.0
    @test dilute.Z == 1.0
    @test dilute.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mw, k, "invalid")
    m2, s2, e2, mw2, k2 = parameters((1,2), 0.03)
    k2[1,2] = 0.1
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5,0.5], m2, s2, e2, k2)
end