using Test
using PCSAFT

const MS = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMAS = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGIES = [89.223, 150.030, 208.110, 236.770]
const MASSES = [28.0134, 16.0425, 44.0956, 86.1754]
const GROUPS = ([1], [2], [3], [4], [1, 2], [2, 3], [3, 4])

function parameters(group)
    ids = GROUPS[group]
    k = zeros(length(ids), length(ids))
    if group == 5
        k[1, 2] = k[2, 1] = 0.03
    end
    return MS[ids], SIGMAS[ids], ENERGIES[ids], MASSES[ids], k
end

# Public reference values are used only in tests.
# group, temperature, pressure, x1, rho, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_STATES = [
    (1, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (5, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (5, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (5, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (5, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (6, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (6, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (6, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (6, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (7, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (7, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (7, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (7, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public homogeneous states" begin
    for row in PUBLIC_STATES
        group, T, P, x1, rho, Z, A, H, S = row
        m, s, e, mw, k = parameters(group)
        x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2.0e-5, atol=0.02)
        @test isapprox(state.Z, Z; rtol=1.0e-5, atol=6.0e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=2.0e-5, atol=0.005)
        @test isapprox(state.Hres_J_mol, H; rtol=2.0e-5, atol=0.03)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1.0e-4, atol=0.003)
        back = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, k)
        @test back.converged
        @test isapprox(back.P_Pa, P; rtol=1.0e-7)
        @test isapprox(sum(x .* state.lnphi) * R * T,
                       state.Gres_J_mol; rtol=1.0e-9, atol=1.0e-8)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; rtol=1.0e-9, atol=1.0e-8)
    end
end

const FUGACITY_REFERENCES = [
    (9, 0.99638409300051378, 0.96594491322778897),
    (10, 1.0085434844332986, 0.86816902826881492),
    (11, 0.99261692620723663, 0.87639600879985691),
    (12, 0.98428009751892209, 0.8886797414182882),
    (13, 1.0040696264200901, 0.90671171562744468),
    (14, 1.137034581456116, 0.63532219578890803),
]

@testset "Public fugacities" begin
    for (index, phi1, phi2) in FUGACITY_REFERENCES
        row = PUBLIC_STATES[index]
        group, T, P, x1 = row[1:4]
        m, s, e, mw, k = parameters(group)
        state = evaluate_state(T, P, [x1, 1.0 - x1], m, s, e, mw, k, "stable")
        @test state.converged
        @test isapprox(state.phi[1], phi1; rtol=1.0e-3, atol=1.0e-5)
        @test isapprox(state.phi[2], phi2; rtol=1.0e-3, atol=1.0e-5)
    end
end

# group, T, liquid x1, P, vapor y1, rhoL, rhoV
const BUBBLE_REFERENCES = [
    (5, 110.0, 0.20, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (5, 110.0, 0.50, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (5, 110.0, 0.80, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (6, 230.0, 0.20, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (6, 230.0, 0.50, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (6, 230.0, 0.65, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (7, 320.0, 0.20, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (7, 320.0, 0.50, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (7, 320.0, 0.80, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906),
]

@testset "Public binary bubble points" begin
    for (group, T, x1, P, y1, rhoL, rhoV) in BUBBLE_REFERENCES
        m, s, e, mw, k = parameters(group)
        x = [x1, 1.0 - x1]
        b = bubble_point(T, x, m, s, e, mw, k)
        @test b.converged
        @test isapprox(b.P_Pa, P; rtol=0.005, atol=1000.0)
        @test isapprox(b.y_vapor[1], y1; atol=0.001)
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        @test isapprox(b.rho_liquid_mol_m3, rhoL; rtol=0.005, atol=0.1)
        @test isapprox(b.rho_vapor_mol_m3, rhoV; rtol=0.005, atol=0.1)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        if b.converged
            l = evaluate_state(T, b.P_Pa, x, m, s, e, mw, k, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
            @test l.converged && v.converged
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs, residual) < 1.0e-6
        end
    end
end

@testset "Limits, derivatives, permutation, and input validation" begin
    m, s, e, mw, k = parameters(5)
    x = [0.4, 0.6]
    T, rho = 320.0, 1000.0
    pressure = evaluate_pressure(T, rho, x, m, s, e, k)
    dr = rho * 1.0e-4
    ap = evaluate_pressure(T, rho + dr, x, m, s, e, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, s, e, k).Ares_J_mol
    @test isapprox(pressure.Z, 1.0 + rho * (ap - am) / (2.0 * dr * R * T);
                   rtol=1.0e-7)

    state = evaluate_state(T, pressure.P_Pa, x, m, s, e, mw, k, "stable")
    dt = 0.01
    atp = evaluate_pressure(T + dt, rho, x, m, s, e, k).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, s, e, k).Ares_J_mol
    ufinite = pressure.Ares_J_mol - T * (atp - atm) / (2.0 * dt)
    @test isapprox(state.Ures_J_mol, ufinite; rtol=1.0e-7, atol=1.0e-5)

    # Differentiate extensive Ares with respect to mole number at fixed V.
    dn = 1.0e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        Np, Nm = sum(np), sum(nm)
        Ap = Np * evaluate_pressure(T, rho * Np, np ./ Np, m, s, e, k).Ares_J_mol
        Am = Nm * evaluate_pressure(T, rho * Nm, nm ./ Nm, m, s, e, k).Ares_J_mol
        mu = (Ap - Am) / (2.0 * dn * R * T)
        @test isapprox(mu, state.lnphi[i] + log(state.Z);
                       rtol=1.0e-7, atol=1.0e-8)
    end

    rev = [2, 1]
    reversed = evaluate_state(T, pressure.P_Pa, x[rev], m[rev], s[rev],
                              e[rev], mw[rev], k[rev, rev], "stable")
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-10)
    @test all(isapprox.(reversed.lnphi, state.lnphi[rev]; atol=1.0e-10))

    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    # Monomeric, zero-energy limit reduces to Carnahan-Starling.
    hard = evaluate_pressure(300.0, 2000.0, [1.0], [1.0], [3.5], [0.0], zeros(1, 1))
    eta = hard.eta
    @test isapprox(hard.Z, (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3;
                   rtol=1.0e-12)

    @test_throws ArgumentError evaluate_pressure(-1.0, rho, x, m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.4, 0.4], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, s, e, k)
    @test_throws DimensionMismatch evaluate_pressure(T, rho, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(T, 1.0e6, x, m, s, e, mw, k, "unknown")
    badk = [0.0 0.03; 0.04 0.0]
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, badk)
end