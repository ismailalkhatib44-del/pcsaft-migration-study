using ChainEOS

# Rounded reference rows from the supplied public EgiChem material.
# Columns are T, P, first component, second component (0 for pure),
# x1, kij, molar density, Z, Ares, Hres and Sres.
const COMPONENTS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

const ROWS = (
    (298.15, 1e6, 1, 0, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1, 0, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 2, 0, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 2, 0, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 3, 0, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 3, 0, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 4, 0, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 4, 0, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 1, 2, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 1, 2, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 1, 2, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 1, 2, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 2, 3, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 2, 3, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 2, 3, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 2, 3, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 3, 4, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 3, 4, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 3, 4, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 3, 4, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

function parameters(ids)
    return ntuple(j -> [COMPONENTS[i][j] for i in ids], 4)
end

function reference_checks()
    R = 8.31446261815324
    for row in ROWS
        T, P, i, j, x1, k, rho, z, a, h, entropy = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        m, sigma, e, mass = parameters(ids)
        s = evaluate_state(T, P, x, m, sigma, e, mass, K, "stable")
        @assert s.converged
        @assert isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.03)
        @assert isapprox(s.Z, z; rtol=5e-4, atol=0.0001)
        @assert isapprox(s.Ares_J_mol, a; rtol=8e-4, atol=0.03)
        @assert isapprox(s.Hres_J_mol, h; rtol=8e-4, atol=0.05)
        @assert isapprox(s.Sres_J_mol_K, entropy; rtol=1e-3, atol=0.0005)
        back = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, e, K)
        @assert isapprox(back.P_Pa, P; rtol=2e-10)
        @assert isapprox(back.Ares_J_mol, s.Ares_J_mol; rtol=2e-10)
        g = s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z)
        @assert isapprox(sum(x .* s.lnphi), g; atol=1e-11)
        @assert isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                         s.Ares_J_mol + R * T * (s.Z - 1.0); atol=1e-8)
    end
end

function derivative_checks()
    T = 330.0
    rho = 1200.0
    m, sigma, e, mass = parameters([2, 3])
    x = [0.35, 0.65]
    K = [0.0 0.02; 0.02 0.0]
    v = evaluate_pressure(T, rho, x, m, sigma, e, K)
    step = rho * 1e-5
    plus = evaluate_pressure(T, rho + step, x, m, sigma, e, K)
    minus = evaluate_pressure(T, rho - step, x, m, sigma, e, K)
    z = 1.0 + rho * (plus.Ares_J_mol - minus.Ares_J_mol) /
        (2.0 * step * 8.31446261815324 * T)
    @assert isapprox(z, v.Z; rtol=1e-8)
    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, e, K)
    @assert zero_state.Z == 1.0
    @assert zero_state.P_Pa == 0.0
    @assert zero_state.Ares_J_mol == 0.0

    s = evaluate_state(T, 2e6, x, m, sigma, e, mass, K, "vapor")
    sr = evaluate_state(T, 2e6, reverse(x), reverse(m), reverse(sigma),
                        reverse(e), reverse(mass), K, "vapor")
    @assert isapprox(s.rho_mol_m3, sr.rho_mol_m3; rtol=1e-10)
    @assert all(isapprox.(s.lnphi, reverse(sr.lnphi); atol=1e-10))

    dt = 0.002
    ap = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, e, K)
    am = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, e, K)
    numerical_entropy = -(ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dt)
    @assert isapprox(numerical_entropy, s.Sres_J_mol_K; atol=1e-7)
end

function equilibrium_checks()
    m, sigma, e, mass = parameters([3, 4])
    K = zeros(2, 2)
    T = 300.0
    x = [0.5, 0.5]
    b = bubble_point(T, x, m, sigma, e, mass, K)
    @assert b.converged
    @assert b.P_Pa > 0.0
    @assert isapprox(sum(b.y_vapor), 1.0; atol=1e-13)
    @assert b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    l = evaluate_state(T, b.P_Pa, x, m, sigma, e, mass, K, "liquid")
    v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, e, mass, K, "vapor")
    @assert maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-7
    @assert isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
    @assert isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)

    endpoint = bubble_point(T, [1.0, 0.0], m, sigma, e, mass, K)
    @assert endpoint.converged
    @assert endpoint.y_vapor == [1.0, 0.0]
end

function rejection_checks()
    m, sigma, e, mass = parameters([1, 2])
    for x in ([0.2, 0.3], [-0.1, 1.1], [NaN, 0.5])
        rejected = false
        try
            evaluate_state(300.0, 1e5, x, m, sigma, e, mass, zeros(2, 2), "stable")
        catch ex
            rejected = ex isa ArgumentError
        end
        @assert rejected
    end
end

reference_checks()
derivative_checks()
equilibrium_checks()
rejection_checks()
println("ChainEOS self-checks passed.")