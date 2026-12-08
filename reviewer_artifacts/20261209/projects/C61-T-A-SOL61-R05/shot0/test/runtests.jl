using Test
using TitanPCSAFT

const PARAMETERS = (
    (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (M=16.0425, m=1.0, sigma=3.7039, epsilon=150.03),
    (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.11),
    (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.77)
)

function inputs(ids, x1=1.0, interaction=0.0)
    p = [PARAMETERS[i] for i in ids]
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    m = [v.m for v in p]
    sigma = [v.sigma for v in p]
    epsilon = [v.epsilon for v in p]
    masses = [v.M for v in p]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return x, m, sigma, epsilon, masses, k
end

# Frozen public rows are used only for validation, never by the EOS.
const STATES = (
    (ids=(1,), T=298.15, P=1e6, x=1.0, k=0.0,
     rho=404.64, Z=0.9969, A=-7.9182, H=-68.22, S=-0.1768),
    (ids=(1,), T=298.15, P=1e7, x=1.0, k=0.0,
     rho=4062.73, Z=0.9929, A=-50.5755, H=-608.18, S=-1.8113),
    (ids=(2,), T=298.15, P=1e6, x=1.0, k=0.0,
     rho=411.07, Z=0.9813, A=-46.8815, H=-163.74, S=-0.2367),
    (ids=(2,), T=298.15, P=1e7, x=1.0, k=0.0,
     rho=4815.90, Z=0.8376, A=-478.8895, H=-1693.05, S=-2.7223),
    (ids=(3,), T=423.15, P=1e6, x=1.0, k=0.0,
     rho=301.06, Z=0.9441, A=-199.8159, H=-615.21, S=-0.5170),
    (ids=(3,), T=423.15, P=1e7, x=1.0, k=0.0,
     rho=5864.61, Z=0.4847, A=-2836.5004, H=-8681.56, S=-9.5284),
    (ids=(4,), T=548.15, P=1e6, x=1.0, k=0.0,
     rho=243.31, Z=0.9018, A=-462.6493, H=-1444.48, S=-0.9745),
    (ids=(4,), T=548.15, P=1e7, x=1.0, k=0.0,
     rho=4475.52, Z=0.4903, A=-5208.2323, H=-17111.90, S=-17.4778),
    (ids=(1, 2), T=298.15, P=2e6, x=0.5, k=0.03,
     rho=822.09, Z=0.9814, A=-47.8709, H=-216.35, S=-0.4103),
    (ids=(1, 2), T=298.15, P=8e6, x=0.25, k=0.03,
     rho=3561.67, Z=0.9061, A=-269.2326, H=-1067.81, S=-1.8976),
    (ids=(1, 2), T=298.15, P=8e6, x=0.5, k=0.03,
     rho=3431.49, Z=0.9405, A=-177.2957, H=-837.18, S=-1.7182),
    (ids=(1, 2), T=298.15, P=8e6, x=0.75, k=0.03,
     rho=3333.73, Z=0.9680, A=-103.8937, H=-651.16, S=-1.5698),
    (ids=(2, 3), T=423.15, P=2e6, x=0.5, k=0.0,
     rho=596.37, Z=0.9532, A=-169.1060, H=-580.44, S=-0.5830),
    (ids=(2, 3), T=423.15, P=8e6, x=0.25, k=0.0,
     rho=3259.66, Z=0.6976, A=-1287.0971, H=-4100.81, S=-4.1349),
    (ids=(2, 3), T=423.15, P=8e6, x=0.5, k=0.0,
     rho=2751.76, Z=0.8263, A=-706.2933, H=-2441.60, S=-2.6569),
    (ids=(2, 3), T=423.15, P=8e6, x=0.75, k=0.0,
     rho=2483.84, Z=0.9155, A=-339.8320, H=-1374.14, S=-1.7414),
    (ids=(3, 4), T=548.15, P=2e6, x=0.5, k=0.0,
     rho=491.64, Z=0.8926, A=-512.7661, H=-1676.75, S=-1.2304),
    (ids=(3, 4), T=548.15, P=8e6, x=0.25, k=0.0,
     rho=3525.82, Z=0.4978, A=-3623.4371, H=-11748.81, S=-10.6481),
    (ids=(3, 4), T=548.15, P=8e6, x=0.5, k=0.0,
     rho=2820.63, Z=0.6223, A=-2363.0848, H=-7785.79, S=-6.7525),
    (ids=(3, 4), T=548.15, P=8e6, x=0.75, k=0.0,
     rho=2363.49, Z=0.7427, A=-1472.5881, H=-5068.77, S=-4.4211)
)

@testset "Public density and caloric references" begin
    for row in STATES
        x, m, sigma, epsilon, masses, kij = inputs(row.ids, row.x, row.k)
        s = evaluate_state(row.T, row.P, x, m, sigma, epsilon,
                           masses, kij, "stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3, row.rho; rtol=2e-4, atol=0.02)
            @test isapprox(s.Z, row.Z; rtol=2e-4, atol=6e-5)
            @test isapprox(s.Ares_J_mol, row.A; rtol=5e-4, atol=0.05)
            @test isapprox(s.Hres_J_mol, row.H; rtol=8e-4, atol=0.5)
            @test isapprox(s.Sres_J_mol_K, row.S; rtol=2e-3, atol=0.001)
            p = evaluate_pressure(row.T, s.rho_mol_m3, x, m,
                                  sigma, epsilon, kij)
            @test p.converged
            @test isapprox(p.P_Pa, row.P; rtol=1e-8, atol=0.002)
            @test isapprox(s.Gres_J_mol,
                           s.Hres_J_mol - row.T * s.Sres_PT_J_mol_K;
                           rtol=1e-10, atol=1e-8)
            @test isapprox(sum(x .* s.lnphi) * R * row.T,
                           s.Gres_J_mol; rtol=1e-10, atol=1e-8)
        end
    end
end

const FUGACITY_ROWS = (
    (index=9, phi=(0.99638409300051378, 0.96594491322778897)),
    (index=10, phi=(1.0085434844332986, 0.86816902826881492)),
    (index=11, phi=(0.99261692620723663, 0.87639600879985691)),
    (index=12, phi=(0.98428009751892209, 0.8886797414182882)),
    (index=13, phi=(1.0040696264200901, 0.90671171562744468)),
    (index=14, phi=(1.137034581456116, 0.63532219578890803))
)

@testset "Public fugacity references" begin
    for f in FUGACITY_ROWS
        row = STATES[f.index]
        x, m, sigma, epsilon, masses, kij = inputs(row.ids, row.x, row.k)
        s = evaluate_state(row.T, row.P, x, m, sigma, epsilon,
                           masses, kij, "stable")
        @test s.converged
        if s.converged
            for i in 1:2
                @test isapprox(s.phi[i], f.phi[i]; rtol=1e-3, atol=1e-5)
            end
        end
    end
end

const BUBBLES = (
    (ids=(1, 2), T=110.0, x=0.2, k=0.03,
     P=472579.46698263625, y=0.8243041722003566,
     rhoL=26193.127074656597, rhoV=566.9511016425299),
    (ids=(1, 2), T=110.0, x=0.5, k=0.03,
     P=852398.2826599112, y=0.9179732310657825,
     rhoL=25429.619792173275, rhoV=1104.2535359385286),
    (ids=(1, 2), T=110.0, x=0.8, k=0.03,
     P=1181814.649573612, y=0.9631577839247548,
     rhoL=23920.71290166181, rhoV=1657.1571345689167),
    (ids=(2, 3), T=230.0, x=0.2, k=0.0,
     P=1896717.7223157017, y=0.9344545956945454,
     rhoL=14056.40663214564, rhoV=1111.4098042329963),
    (ids=(2, 3), T=230.0, x=0.5, k=0.0,
     P=4772200.340716228, y=0.9575369907804114,
     rhoL=15309.891320543467, rhoV=3442.9827935899625),
    (ids=(2, 3), T=230.0, x=0.65, k=0.0,
     P=6287002.442730186, y=0.9527438055981285,
     rhoL=15545.320036513773, rhoV=5413.734386659328),
    (ids=(3, 4), T=320.0, x=0.2, k=0.0,
     P=303604.0263022044, y=0.8587860522549415,
     rhoL=7852.118129114919, rhoV=120.03412025846812),
    (ids=(3, 4), T=320.0, x=0.5, k=0.0,
     P=730617.8159013254, y=0.956006051786532,
     rhoL=8788.39269658902, rhoV=307.0783460380258),
    (ids=(3, 4), T=320.0, x=0.8, k=0.0,
     P=1219911.885996888, y=0.9865035641696666,
     rhoL=9816.185787641556, rhoV=557.6382807353906)
)

@testset "Public bubble references and equilibrium" begin
    for row in BUBBLES
        x, m, sigma, epsilon, masses, kij = inputs(row.ids, row.x, row.k)
        b = bubble_point(row.T, x, m, sigma, epsilon, masses, kij)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa, row.P; rtol=0.005, atol=1000.0)
            @test isapprox(b.y_vapor[1], row.y; atol=0.001)
            @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
            @test isapprox(b.rho_liquid_mol_m3, row.rhoL;
                           rtol=0.005, atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3, row.rhoV;
                           rtol=0.005, atol=0.1)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0

            l = evaluate_state(row.T, b.P_Pa, x, m, sigma, epsilon,
                               masses, kij, "liquid")
            v = evaluate_state(row.T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                               masses, kij, "vapor")
            @test l.converged && v.converged
            if l.converged && v.converged
                balance = log.(x) + l.lnphi -
                          log.(b.y_vapor) - v.lnphi
                @test maximum(abs.(balance)) < 2e-7
            end
        end
    end
end

@testset "Thermodynamic derivative and component ordering" begin
    x, m, sigma, epsilon, masses, kij = inputs((1, 2), 0.37, 0.03)
    T, rho = 170.0, 2400.0
    h = rho * 1e-5
    center = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    lower = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    upper = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    density_Z = 1.0 + rho / (R * T) *
                (upper.Ares_J_mol - lower.Ares_J_mol) / (2h)
    @test isapprox(center.Z, density_Z; rtol=1e-7, atol=1e-8)

    a = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       masses, kij, "stable")
    order = [2, 1]
    b = evaluate_state(298.15, 8e6, x[order], m[order], sigma[order],
                       epsilon[order], masses[order], kij[order, order], "stable")
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol=1e-10)
        @test isapprox(a.lnphi, b.lnphi[order]; rtol=1e-9, atol=1e-10)
    end

    bx, bm, bs, be, bw, bk = inputs((1, 2), 0.2, 0.03)
    bubble = bubble_point(110.0, bx, bm, bs, be, bw, bk)
    reversed = bubble_point(110.0, bx[order], bm[order], bs[order],
                            be[order], bw[order], bk[order, order])
    @test bubble.converged && reversed.converged
    if bubble.converged && reversed.converged
        @test isapprox(bubble.P_Pa, reversed.P_Pa; rtol=1e-6)
        @test isapprox(bubble.y_vapor, reversed.y_vapor[order];
                       rtol=1e-6, atol=1e-7)
    end
end

@testset "Limits, validation, and pure endpoints" begin
    x, m, sigma, epsilon, masses, kij = inputs((2,))
    zero = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 0.1, x, m, sigma, epsilon,
                            masses, kij, "vapor")
    @test dilute.converged
    if dilute.converged
        @test abs(dilute.Z - 1.0) < 1e-7
        @test abs(dilute.lnphi[1]) < 1e-7
        @test isapprox(dilute.rho_mol_m3, 0.1 / (R * 300.0); rtol=1e-7)
    end

    @test_throws ArgumentError evaluate_state(0.0, 1e5, x, m, sigma, epsilon,
                                              masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sigma, epsilon,
                                              masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.8], m, sigma, epsilon,
                                              masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, sigma, epsilon,
                                              masses, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [1.0, 2.0],
                                                 sigma, epsilon, kij)
    xx, mm, ss, ee, ww, kk = inputs((1, 2), 0.3, 0.03)
    bad = copy(kk)
    bad[2, 1] = 0.2
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, xx, mm, ss, ee, bad)

    endpoint = bubble_point(110.0, [0.0, 1.0], mm, ss, ee, ww, kk)
    pure = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test endpoint.converged && pure.converged
    if endpoint.converged && pure.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol=1e-7)
    end
end