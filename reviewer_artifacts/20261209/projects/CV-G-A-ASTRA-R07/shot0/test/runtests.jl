using Test
using GrossPCSAFT

const COMPONENTS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "hexane" => (3.0576, 3.7983, 236.770, 86.1754),
)

function parameters(names)
    rows = [COMPONENTS[name] for name in names]
    return ([r[1] for r in rows], [r[2] for r in rows],
            [r[3] for r in rows], [r[4] for r in rows])
end

@testset "Public homogeneous references" begin
    lines = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in lines[2:end]
        fields = split(line, ','; keepempty=true)
        names = isempty(fields[2]) ? [fields[1]] : [fields[1], fields[2]]
        T, P, x1, k, rr, zr, ar, hr, sr =
            parse.(Float64, fields[3:end])
        m, sigma, energy, mass = parameters(names)
        x = length(names) == 1 ? [1.0] : [x1, 1 - x1]
        K = length(names) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        s = evaluate_state(T, P, x, m, sigma, energy, mass, K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rr; rtol=3e-4, atol=0.02)
        @test isapprox(s.Z, zr; atol=7e-5)
        @test isapprox(s.Ares_J_mol, ar; rtol=5e-4, atol=0.1)
        @test isapprox(s.Hres_J_mol, hr; rtol=5e-4, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, sr; rtol=3e-3, atol=0.01)

        fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, energy, K)
        @test isapprox(fixed.P_Pa, P; rtol=1e-8, atol=1e-3)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-12)
        @test isapprox(s.Hres_J_mol - R * T * (s.Z - 1),
                       s.Ares_J_mol + T * s.Sres_J_mol_K;
                       rtol=1e-11, atol=1e-9)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                       rtol=1e-11, atol=1e-9)
        @test isapprox(s.Gres_J_mol / (R * T), sum(x .* s.lnphi);
                       rtol=1e-9, atol=1e-10)
    end
end

@testset "Public fugacity references" begin
    cases = [
        ("N2", "CH4", 298.15, 2e6, 0.50, 0.03,
         0.99638409300051378, 0.96594491322778897),
        ("N2", "CH4", 298.15, 8e6, 0.25, 0.03,
         1.0085434844332986, 0.86816902826881492),
        ("N2", "CH4", 298.15, 8e6, 0.50, 0.03,
         0.99261692620723663, 0.87639600879985691),
        ("N2", "CH4", 298.15, 8e6, 0.75, 0.03,
         0.98428009751892209, 0.8886797414182882),
        ("CH4", "propane", 423.15, 2e6, 0.50, 0.0,
         1.0040696264200901, 0.90671171562744468),
        ("CH4", "propane", 423.15, 8e6, 0.25, 0.0,
         1.137034581456116, 0.63532219578890803),
    ]
    for (n1, n2, T, P, x1, k, f1, f2) in cases
        m, sigma, energy, mass = parameters([n1, n2])
        s = evaluate_state(T, P, [x1, 1 - x1], m, sigma, energy,
                           mass, [0.0 k; k 0.0], "stable")
        @test s.converged
        @test abs(exp(s.lnphi[1]) - f1) <= 0.001 * abs(f1) + 1e-5
        @test abs(exp(s.lnphi[2]) - f2) <= 0.001 * abs(f2) + 1e-5
    end
end

@testset "Public bubble references" begin
    cases = [
        ("N2", "CH4", 110.0, 0.20, 0.03, 472579.46698263625,
         0.8243041722003566, 26193.127074656597, 566.9511016425299),
        ("N2", "CH4", 110.0, 0.50, 0.03, 852398.2826599112,
         0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        ("N2", "CH4", 110.0, 0.80, 0.03, 1181814.649573612,
         0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        ("CH4", "propane", 230.0, 0.20, 0.0, 1896717.7223157017,
         0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        ("CH4", "propane", 230.0, 0.50, 0.0, 4772200.340716228,
         0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        ("CH4", "propane", 230.0, 0.65, 0.0, 6287002.442730186,
         0.9527438055981285, 15545.320036513773, 5413.734386659328),
        ("propane", "hexane", 320.0, 0.20, 0.0, 303604.0263022044,
         0.8587860522549415, 7852.118129114919, 120.03412025846812),
        ("propane", "hexane", 320.0, 0.50, 0.0, 730617.8159013254,
         0.9560060517865320, 8788.39269658902, 307.0783460380258),
        ("propane", "hexane", 320.0, 0.80, 0.0, 1219911.885996888,
         0.9865035641696666, 9816.185787641556, 557.6382807353906),
    ]
    for (n1, n2, T, x1, k, pr, yr, rlr, rvr) in cases
        m, sigma, energy, mass = parameters([n1, n2])
        K = [0.0 k; k 0.0]
        x = [x1, 1 - x1]
        b = bubble_point(T, x, m, sigma, energy, mass, K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - pr) <= 0.005 * pr + 1000
            @test abs(b.y_vapor[1] - yr) <= 0.001
            @test abs(sum(b.y_vapor) - 1) <= 1e-12
            @test abs(b.rho_liquid_mol_m3 - rlr) <= 0.005 * rlr + 0.1
            @test abs(b.rho_vapor_mol_m3 - rvr) <= 0.005 * rvr + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x,
                                   m, sigma, energy, K)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor,
                                   m, sigma, energy, K)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=1e-7, atol=0.01)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=1e-7, atol=0.01)
        end
    end
end

@testset "Derivatives, limits, permutation, and validation" begin
    m, sigma, energy, mass = parameters(["N2", "CH4"])
    K = [0.0 0.03; 0.03 0.0]
    x = [0.3, 0.7]
    T, rho = 300.0, 3000.0
    h = rho * 1e-5
    center = evaluate_pressure(T, rho, x, m, sigma, energy, K)
    plus = evaluate_pressure(T, rho + h, x, m, sigma, energy, K)
    minus = evaluate_pressure(T, rho - h, x, m, sigma, energy, K)
    da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h * R * T)
    @test isapprox(center.Z, 1 + rho * da_drho; rtol=1e-7)

    s = evaluate_state(T, 5e6, x, m, sigma, energy, mass, K, "stable")
    rev = [2, 1]
    sr = evaluate_state(T, 5e6, x[rev], m[rev], sigma[rev],
                        energy[rev], mass[rev], K[rev, rev], "stable")
    @test isapprox(s.rho_mol_m3, sr.rho_mol_m3; rtol=1e-10)
    @test isapprox(s.lnphi, sr.lnphi[rev]; rtol=1e-9, atol=1e-11)

    zero_density = evaluate_pressure(T, 0.0, x, m, sigma, energy, K)
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1e-6, x, m, sigma, energy, K)
    @test abs(dilute.Z - 1) < 1e-8

    @test_throws ArgumentError evaluate_pressure(
        -1.0, rho, x, m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, [0.3, 0.8], m, sigma, energy, K)
    @test_throws ArgumentError evaluate_pressure(
        T, rho, x, m, sigma, energy, [0.0 0.01; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(
        T, 0.0, x, m, sigma, energy, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        T, 1e5, x, m, sigma, energy, [-1.0, 16.0], K, "stable")
end