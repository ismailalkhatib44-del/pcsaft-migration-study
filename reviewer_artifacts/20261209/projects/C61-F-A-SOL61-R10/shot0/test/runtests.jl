using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function inputs(i, j, x1)
    indices = j == 0 ? [i] : [i, j]
    x = j == 0 ? [1.0] : [x1, 1.0 - x1]
    k = zeros(length(indices), length(indices))
    if j != 0 && Set(indices) == Set([1, 2])
        k[1, 2] = k[2, 1] = 0.030
    end
    return (x=x, m=M[indices], sigma=SIGMA[indices],
            epsilon=EPSILON[indices], mw=MW[indices], kij=k)
end

# Public fixtures are used only here, never by the implementation.
# (component indices, T, P, x1, rho, Z, Ares, Hres, Sres at fixed rho)
const STATE_REFERENCES = [
    (1, 0, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Twenty supplied density and caloric states" begin
    for (i, j, T, P, x1, rho, Z, A, H, S) in STATE_REFERENCES
        p = inputs(i, j, x1)
        state = evaluate_state(T, P, p.x, p.m, p.sigma,
                               p.epsilon, p.mw, p.kij, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, rho; rtol=1.0e-3, atol=0.1)
            @test isapprox(state.Z, Z; rtol=1.0e-3, atol=1.0e-4)
            @test isapprox(state.Ares_J_mol, A; rtol=2.0e-3, atol=0.02)
            @test isapprox(state.Hres_J_mol, H; rtol=2.0e-3, atol=0.05)
            @test isapprox(state.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.005)
            pressure = evaluate_pressure(T, state.rho_mol_m3, p.x,
                                         p.m, p.sigma, p.epsilon, p.kij)
            @test pressure.converged
            @test isapprox(pressure.P_Pa, P; rtol=3.0e-9, atol=1.0e-4)
            @test isapprox(state.Gres_J_mol,
                           R * T * sum(p.x .* state.lnphi);
                           rtol=1.0e-10, atol=1.0e-8)
        end
    end
end

# (i,j,T,P,x1,phi1,phi2)
const FUGACITY_REFERENCES = [
    (1, 2, 298.15, 2.0e6, 0.50, 0.99638409300051378, 0.96594491322778897),
    (1, 2, 298.15, 8.0e6, 0.25, 1.0085434844332986, 0.86816902826881492),
    (1, 2, 298.15, 8.0e6, 0.50, 0.99261692620723663, 0.87639600879985691),
    (1, 2, 298.15, 8.0e6, 0.75, 0.98428009751892209, 0.8886797414182882),
    (2, 3, 423.15, 2.0e6, 0.50, 1.0040696264200901, 0.90671171562744468),
    (2, 3, 423.15, 8.0e6, 0.25, 1.137034581456116, 0.63532219578890803)
]

@testset "Six supplied fugacity states" begin
    for (i, j, T, P, x1, phi1, phi2) in FUGACITY_REFERENCES
        p = inputs(i, j, x1)
        s = evaluate_state(T, P, p.x, p.m, p.sigma,
                           p.epsilon, p.mw, p.kij, "stable")
        @test s.converged
        if s.converged
            @test abs(s.phi[1] - phi1) <= 0.001 * phi1 + 1.0e-5
            @test abs(s.phi[2] - phi2) <= 0.001 * phi2 + 1.0e-5
        end
    end
end

# (i,j,T,x1,P,y1,rhoL,rhoV)
const BUBBLE_REFERENCES = [
    (1, 2, 110.0, 0.20, 472579.46698263625, 0.8243041722003566,
     26193.127074656597, 566.9511016425299),
    (1, 2, 110.0, 0.50, 852398.2826599112, 0.9179732310657825,
     25429.619792173275, 1104.2535359385286),
    (1, 2, 110.0, 0.80, 1181814.649573612, 0.9631577839247548,
     23920.71290166181, 1657.1571345689167),
    (2, 3, 230.0, 0.20, 1896717.7223157017, 0.9344545956945454,
     14056.40663214564, 1111.4098042329963),
    (2, 3, 230.0, 0.50, 4772200.340716228, 0.9575369907804114,
     15309.891320543467, 3442.9827935899625),
    (2, 3, 230.0, 0.65, 6287002.442730186, 0.9527438055981285,
     15545.320036513773, 5413.734386659328),
    (3, 4, 320.0, 0.20, 303604.0263022044, 0.8587860522549415,
     7852.118129114919, 120.03412025846812),
    (3, 4, 320.0, 0.50, 730617.8159013254, 0.956006051786532,
     8788.39269658902, 307.0783460380258),
    (3, 4, 320.0, 0.80, 1219911.885996888, 0.9865035641696666,
     9816.185787641556, 557.6382807353906)
]

@testset "Nine supplied binary bubble points" begin
    for (i, j, T, x1, P, y1, rl, rv) in BUBBLE_REFERENCES
        p = inputs(i, j, x1)
        b = bubble_point(T, p.x, p.m, p.sigma, p.epsilon, p.mw, p.kij)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa - P) <= 0.005 * P + 1000.0
            @test abs(b.y_vapor[1] - y1) <= 0.001
            @test abs(b.y_vapor[2] - (1.0 - y1)) <= 0.001
            @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
            @test all(v -> v > 0.0, b.y_vapor)
            @test abs(b.rho_liquid_mol_m3 - rl) <= 0.005 * rl + 0.1
            @test abs(b.rho_vapor_mol_m3 - rv) <= 0.005 * rv + 0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            l = evaluate_state(T, b.P_Pa, p.x, p.m, p.sigma,
                               p.epsilon, p.mw, p.kij, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, p.m, p.sigma,
                               p.epsilon, p.mw, p.kij, "vapor")
            @test l.converged && v.converged
            if l.converged && v.converged
                error = log.(p.x) + l.lnphi - log.(b.y_vapor) - v.lnphi
                @test maximum(abs.(error)) <= 1.0e-7
            end
        end
    end
end

@testset "Independent derivative and ordering checks" begin
    p = inputs(1, 2, 0.25)
    s = evaluate_state(298.15, 8.0e6, p.x, p.m, p.sigma,
                       p.epsilon, p.mw, p.kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = rho * 1.0e-4
        plus = evaluate_pressure(298.15, rho + h, p.x,
                                 p.m, p.sigma, p.epsilon, p.kij)
        minus = evaluate_pressure(298.15, rho - h, p.x,
                                  p.m, p.sigma, p.epsilon, p.kij)
        numerical_Z = 1.0 + rho *
            (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h * R * 298.15)
        @test isapprox(numerical_Z, s.Z; rtol=1.0e-7, atol=1.0e-8)

        ht = 0.01
        at_plus = evaluate_pressure(298.15 + ht, rho, p.x,
                                    p.m, p.sigma, p.epsilon, p.kij)
        at_minus = evaluate_pressure(298.15 - ht, rho, p.x,
                                     p.m, p.sigma, p.epsilon, p.kij)
        numerical_Sv = -(at_plus.Ares_J_mol - at_minus.Ares_J_mol) / (2.0 * ht)
        @test isapprox(numerical_Sv, s.Sres_J_mol_K; rtol=1.0e-7, atol=1.0e-7)

        reversed = evaluate_state(298.15, 8.0e6, reverse(p.x), reverse(p.m),
                                  reverse(p.sigma), reverse(p.epsilon),
                                  reverse(p.mw), p.kij[[2, 1], [2, 1]], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-10)
        @test all(isapprox.(reversed.phi, reverse(s.phi); rtol=1.0e-10))
    end
end

@testset "Subcritical density branches and ideal limit" begin
    p = inputs(2, 0, 1.0)
    vapor = evaluate_state(150.0, 1.0e6, p.x, p.m, p.sigma,
                           p.epsilon, p.mw, p.kij, "vapor")
    liquid = evaluate_state(150.0, 1.0e6, p.x, p.m, p.sigma,
                            p.epsilon, p.mw, p.kij, "liquid")
    stable = evaluate_state(150.0, 1.0e6, p.x, p.m, p.sigma,
                            p.epsilon, p.mw, p.kij, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    if vapor.converged && liquid.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test isapprox(stable.Gres_J_mol,
                       min(vapor.Gres_J_mol, liquid.Gres_J_mol);
                       rtol=1.0e-10, atol=1.0e-8)
    end
    ideal = evaluate_pressure(300.0, 0.0, p.x, p.m,
                              p.sigma, p.epsilon, p.kij)
    @test ideal.converged
    @test ideal.P_Pa == 0.0
    @test ideal.Z == 1.0
    @test ideal.Ares_J_mol == 0.0
end

@testset "Input validation" begin
    p = inputs(1, 2, 0.5)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e6, p.x, p.m, p.sigma, p.epsilon, p.mw, p.kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, p.x, p.m, p.sigma, p.epsilon, p.mw, p.kij, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.2], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, p.x, [1.0], p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, p.x, p.m, p.sigma, p.epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, p.x, p.m, p.sigma, p.epsilon, p.kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, p.x, p.m, p.sigma, p.epsilon, p.mw, p.kij, "unknown")
end