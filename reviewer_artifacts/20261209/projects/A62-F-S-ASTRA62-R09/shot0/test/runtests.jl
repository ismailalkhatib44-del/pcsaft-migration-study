using ChainEOS

# Public reference values are used exclusively in these checks.
# Columns of each property tuple are rho, Z, Ares, Hres, Sres.
const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components, k=0.0)
    n = length(components)
    m = [p[1] for p in components]
    sigma = [p[2] for p in components]
    energy = [p[3] for p in components]
    mass = [p[4] for p in components]
    K = zeros(n, n)
    if n == 2
        K[1,2] = K[2,1] = k
    end
    return m, sigma, energy, mass, K
end

function check_state(components, k, T, Pbar, x1, expected)
    m, sigma, energy, mass, K = parameters(components, k)
    x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
    P = Pbar * 1.0e5
    s = evaluate_state(T, P, x, m, sigma, energy, mass, K, "stable")
    @assert s.converged
    values = (s.rho_mol_m3, s.Z, s.Ares_J_mol, s.Hres_J_mol, s.Sres_J_mol_K)
    tolerances = (0.02, 0.0001, 0.03, 0.1, 0.001)
    for i in 1:5
        @assert isapprox(values[i], expected[i]; rtol=0.003, atol=tolerances[i])
    end
    q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, energy, K)
    @assert q.converged
    @assert isapprox(q.P_Pa, P; rtol=1.0e-9)
    @assert isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-10)
    @assert isapprox(s.Hres_J_mol - s.Ares_J_mol,
                     T * s.Sres_J_mol_K + ChainEOS.R * T * (s.Z - 1.0);
                     rtol=1.0e-10, atol=1.0e-9)
    @assert isapprox(sum(x .* s.lnphi),
                     s.Ares_J_mol / (ChainEOS.R * T) + s.Z - 1.0 - log(s.Z);
                     atol=1.0e-10)
end

check_state((nitrogen,), 0.0, 298.15, 10, 1.0,
            (404.64, 0.9969, -7.9182, -68.22, -0.1768))
check_state((nitrogen,), 0.0, 298.15, 100, 1.0,
            (4062.73, 0.9929, -50.5755, -608.18, -1.8113))
check_state((methane,), 0.0, 298.15, 10, 1.0,
            (411.07, 0.9813, -46.8815, -163.74, -0.2367))
check_state((methane,), 0.0, 298.15, 100, 1.0,
            (4815.90, 0.8376, -478.8895, -1693.05, -2.7223))
check_state((propane,), 0.0, 423.15, 10, 1.0,
            (301.06, 0.9441, -199.8159, -615.21, -0.5170))
check_state((propane,), 0.0, 423.15, 100, 1.0,
            (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284))
check_state((hexane,), 0.0, 548.15, 10, 1.0,
            (243.31, 0.9018, -462.6493, -1444.48, -0.9745))
check_state((hexane,), 0.0, 548.15, 100, 1.0,
            (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778))

check_state((nitrogen, methane), 0.030, 298.15, 20, 0.50,
            (822.09, 0.9814, -47.8709, -216.35, -0.4103))
check_state((nitrogen, methane), 0.030, 298.15, 80, 0.25,
            (3561.67, 0.9061, -269.2326, -1067.81, -1.8976))
check_state((nitrogen, methane), 0.030, 298.15, 80, 0.50,
            (3431.49, 0.9405, -177.2957, -837.18, -1.7182))
check_state((nitrogen, methane), 0.030, 298.15, 80, 0.75,
            (3333.73, 0.9680, -103.8937, -651.16, -1.5698))

check_state((methane, propane), 0.0, 423.15, 20, 0.50,
            (596.37, 0.9532, -169.1060, -580.44, -0.5830))
check_state((methane, propane), 0.0, 423.15, 80, 0.25,
            (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349))
check_state((methane, propane), 0.0, 423.15, 80, 0.50,
            (2751.76, 0.8263, -706.2933, -2441.60, -2.6569))
check_state((methane, propane), 0.0, 423.15, 80, 0.75,
            (2483.84, 0.9155, -339.8320, -1374.14, -1.7414))

check_state((propane, hexane), 0.0, 548.15, 20, 0.50,
            (491.64, 0.8926, -512.7661, -1676.75, -1.2304))
check_state((propane, hexane), 0.0, 548.15, 80, 0.25,
            (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481))
check_state((propane, hexane), 0.0, 548.15, 80, 0.50,
            (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525))
check_state((propane, hexane), 0.0, 548.15, 80, 0.75,
            (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211))

function check_derivatives()
    m, sigma, energy, mass, K = parameters((methane, propane), 0.017)
    x = [0.37, 0.63]
    T = 350.0
    rho = 3400.0
    p = evaluate_pressure(T, rho, x, m, sigma, energy, K)
    h = 1.0e-5
    plus = evaluate_pressure(T, rho * (1.0 + h), x, m, sigma, energy, K)
    minus = evaluate_pressure(T, rho * (1.0 - h), x, m, sigma, energy, K)
    zr = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h * ChainEOS.R * T)
    @assert isapprox(zr, p.Z - 1.0; rtol=1.0e-7, atol=1.0e-9)

    q = evaluate_pressure(T, rho, reverse(x), reverse(m), reverse(sigma),
                          reverse(energy), K)
    @assert isapprox(q.Z, p.Z; atol=1.0e-12)
    @assert isapprox(q.Ares_J_mol, p.Ares_J_mol; atol=1.0e-9)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, energy, K)
    @assert zero_state.Z == 1.0
    @assert zero_state.P_Pa == 0.0
    @assert zero_state.Ares_J_mol == 0.0
end

function check_bubble()
    m, sigma, energy, mass, K = parameters((propane, hexane))
    x = [0.5, 0.5]
    T = 300.0
    b = bubble_point(T, x, m, sigma, energy, mass, K)
    @assert b.converged
    @assert b.P_Pa > 0.0
    @assert b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    @assert isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
    L = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, K, "liquid")
    V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, K, "vapor")
    @assert isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-7)
    @assert isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-7)
    for i in 1:2
        @assert abs(log(x[i]) + L.lnphi[i] -
                    log(b.y_vapor[i]) - V.lnphi[i]) < 1.0e-7
    end
end

function check_rejection()
    m, sigma, energy, mass, K = parameters((nitrogen, methane), 0.03)
    rejected = false
    try
        evaluate_state(298.15, 1.0e5, [0.5, 0.6], m, sigma, energy, mass,
                       K, "stable")
    catch err
        rejected = err isa ArgumentError
    end
    @assert rejected
end

check_derivatives()
check_bubble()
check_rejection()
println("ChainEOS self-checks passed.")