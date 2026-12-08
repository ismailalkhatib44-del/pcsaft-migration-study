using Test
using PCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, M=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.03, M=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.11, M=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.77, M=86.1754),
)

function parameters(ids, interaction=0.0)
    comps = [COMPONENTS[i] for i in ids]
    m = [c.m for c in comps]
    sigma = [c.sigma for c in comps]
    epsilon = [c.epsilon for c in comps]
    M = [c.M for c in comps]
    n = length(ids)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return m, sigma, epsilon, M, kij
end

# Public display precision is retained here, never used by the implementation.
const PUBLIC_STATES = (
    ((1,), 298.15, 1e6, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22),
    ((1,), 298.15, 1e7, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18),
    ((2,), 298.15, 1e6, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74),
    ((2,), 298.15, 1e7, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05),
    ((3,), 423.15, 1e6, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21),
    ((3,), 423.15, 1e7, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56),
    ((4,), 548.15, 1e6, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48),
    ((4,), 548.15, 1e7, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90),
    ((1, 2), 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35),
    ((1, 2), 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81),
    ((1, 2), 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18),
    ((1, 2), 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16),
    ((2, 3), 423.15, 2e6, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44),
    ((2, 3), 423.15, 8e6, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81),
    ((2, 3), 423.15, 8e6, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60),
    ((2, 3), 423.15, 8e6, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14),
    ((3, 4), 548.15, 2e6, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75),
    ((3, 4), 548.15, 8e6, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81),
    ((3, 4), 548.15, 8e6, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79),
    ((3, 4), 548.15, 8e6, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77),
)

# The public entropy convention is the ideal-gas reference at the same T,v.
const PUBLIC_ENTROPIES = (
    -0.1768, -1.8113, -0.2367, -2.7223, -0.5170,
    -9.5284, -0.9745, -17.4778, -0.4103, -1.8976,
    -1.7182, -1.5698, -0.5830, -4.1349, -2.6569,
    -1.7414, -1.2304, -10.6481, -6.7525, -4.4211,
)

@testset "Public homogeneous states and identities" begin
    for (row, entropy) in zip(PUBLIC_STATES, PUBLIC_ENTROPIES)
        ids, T, P, x1, k, rho, z, a, h = row
        m, sigma, epsilon, M, kij = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, M, kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Z, z; rtol=5e-4, atol=6e-5)
        @test isapprox(s.Ares_J_mol, a; rtol=2e-3, atol=0.1)
        @test isapprox(s.Hres_J_mol, h; rtol=2e-3, atol=0.3)
        @test abs(s.Sres_J_mol_K - entropy) <= 0.005 + 0.005 * abs(entropy)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + PCSAFT.R * log(s.Z);
                       rtol=1e-12, atol=1e-10)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; rtol=1e-12, atol=1e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + PCSAFT.R * T * (s.Z - 1);
                       rtol=1e-12, atol=1e-8)
        @test isapprox(sum(x .* s.lnphi) * PCSAFT.R * T,
                       s.Gres_J_mol; rtol=1e-11, atol=1e-8)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=1e-8)
        @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1e-11, atol=1e-8)
    end
end

const PUBLIC_FUGACITY = (
    ((1, 2), 298.15, 2e6, 0.50, 0.03, 0.99638409300051378, 0.96594491322778897),
    ((1, 2), 298.15, 8e6, 0.25, 0.03, 1.0085434844332986, 0.86816902826881492),
    ((1, 2), 298.15, 8e6, 0.50, 0.03, 0.99261692620723663, 0.87639600879985691),
    ((1, 2), 298.15, 8e6, 0.75, 0.03, 0.98428009751892209, 0.8886797414182882),
    ((2, 3), 423.15, 2e6, 0.50, 0.0, 1.0040696264200901, 0.90671171562744468),
    ((2, 3), 423.15, 8e6, 0.25, 0.0, 1.137034581456116, 0.63532219578890803),
)

@testset "Public fugacity" begin
    for (ids, T, P, x1, k, phi1, phi2) in PUBLIC_FUGACITY
        m, sigma, epsilon, M, kij = parameters(ids, k)
        s = evaluate_state(T, P, [x1, 1 - x1],
                           m, sigma, epsilon, M, kij, "stable")
        @test s.converged
        @test isapprox(s.phi[1], phi1; rtol=0.001, atol=1e-5)
        @test isapprox(s.phi[2], phi2; rtol=0.001, atol=1e-5)
    end
end

const PUBLIC_BUBBLES = (
    ((1, 2), 110.0, 0.2, 0.03, 472579.46698263625,
     0.8243041722003566, 26193.127074656597, 566.9511016425299),
    ((1, 2), 110.0, 0.5, 0.03, 852398.2826599112,
     0.9179732310657825, 25429.619792173275, 1104.2535359385286),
    ((1, 2), 110.0, 0.8, 0.03, 1181814.649573612,
     0.9631577839247548, 23920.71290166181, 1657.1571345689167),
    ((2, 3), 230.0, 0.2, 0.0, 1896717.7223157017,
     0.9344545956945454, 14056.40663214564, 1111.4098042329963),
    ((2, 3), 230.0, 0.5, 0.0, 4772200.340716228,
     0.9575369907804114, 15309.891320543467, 3442.9827935899625),
    ((2, 3), 230.0, 0.65, 0.0, 6287002.442730186,
     0.9527438055981285, 15545.320036513773, 5413.734386659328),
    ((3, 4), 320.0, 0.2, 0.0, 303604.0263022044,
     0.8587860522549415, 7852.118129114919, 120.03412025846812),
    ((3, 4), 320.0, 0.5, 0.0, 730617.8159013254,
     0.956006051786532, 8788.39269658902, 307.0783460380258),
    ((3, 4), 320.0, 0.8, 0.0, 1219911.885996888,
     0.9865035641696666, 9816.185787641556, 557.6382807353906),
)

@testset "Public bubbles" begin
    for (ids, T, x1, k, P, y1, rl, rv) in PUBLIC_BUBBLES
        m, sigma, epsilon, M, kij = parameters(ids, k)
        x = [x1, 1 - x1]
        b = bubble_point(T, x, m, sigma, epsilon, M, kij)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, P; rtol=0.005, atol=1000)
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test isapprox(b.rho_liquid_mol_m3, rl; rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, rv; rtol=0.005, atol=0.1)
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            liquid = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, M, kij, "liquid")
            vapor = evaluate_state(T, b.P_Pa, b.y_vapor,
                                   m, sigma, epsilon, M, kij, "vapor")
            @test liquid.converged && vapor.converged
            @test maximum(abs.(log.(x) + liquid.lnphi -
                                log.(b.y_vapor) - vapor.lnphi)) < 1e-6
        end
    end
end

@testset "Limits, derivatives, and validation" begin
    m, sigma, epsilon, M, kij = parameters((2, 3))
    vacuum = evaluate_pressure(300.0, 0.0, [0.4, 0.6],
                               m, sigma, epsilon, kij)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0

    T, rho, x = 350.0, 1800.0, [0.4, 0.6]
    s0 = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    h = 0.05
    sp = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    sm = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    @test isapprox((sp.P_Pa - sm.P_Pa) / (2 * h),
                   s0.dP_drho_Pa_m3_mol; rtol=2e-7)
    @test isapprox(1 + rho * (sp.Ares_J_mol - sm.Ares_J_mol) /
                       (2 * h * PCSAFT.R * T), s0.Z; rtol=2e-7)

    # Entropy is minus the temperature derivative of molar Ares at fixed rho.
    state = evaluate_state(300.0, 1e6, x, m, sigma, epsilon, M, kij, "stable")
    @test state.converged
    if state.converged
        dt = 0.01
        ap = evaluate_pressure(300.0 + dt, state.rho_mol_m3,
                               x, m, sigma, epsilon, kij)
        am = evaluate_pressure(300.0 - dt, state.rho_mol_m3,
                               x, m, sigma, epsilon, kij)
        @test isapprox(-(ap.Ares_J_mol - am.Ares_J_mol) / (2 * dt),
                       state.Sres_J_mol_K; rtol=2e-7, atol=1e-8)
    end

    @test_throws ArgumentError evaluate_pressure(
        -1.0, rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, -rho, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [0.4, 0.4], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [-0.1, 1.1], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m[1:1], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        T, 0.0, x, m, sigma, epsilon, M, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        T, 1e6, x, m, sigma, epsilon, M, kij, "unknown")

    # Binary endpoints reduce to the active pure fluid without log(0).
    mp, sigmap, ep, Mp, kp = parameters((2,))
    pure = bubble_point(110.0, [1.0], mp, sigmap, ep, Mp, kp)
    mb, sigmab, eb, Mb, kb = parameters((1, 2), 0.03)
    endpoint = bubble_point(110.0, [0.0, 1.0], mb, sigmab, eb, Mb, kb)
    @test pure.converged && endpoint.converged
    if pure.converged && endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test isapprox(pure.P_Pa, endpoint.P_Pa; rtol=1e-10)
    end
end