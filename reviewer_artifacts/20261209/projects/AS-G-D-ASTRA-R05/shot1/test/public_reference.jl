using PCSAFT

# These data belong only to the diagnostic comparison, never to the EOS.
const REFERENCE_COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function compare_public_reference()
    path = joinpath(@__DIR__, "data", "public_reference.csv")
    lines = readlines(path)
    println("case_id,converged,rho_error_mol_m3,Z_error,Ares_error_J_mol," *
            "Hres_error_J_mol,Sres_error_J_mol_K,reference_identity_error_J_mol," *
            "within_display_rounding")
    for line in lines[2:end]
        isempty(strip(line)) && continue
        row = split(line, ','; keepempty=true)
        id = row[1]
        T = parse(Float64, row[2])
        P = parse(Float64, row[3])
        x1 = parse(Float64, row[4])
        names = isempty(row[6]) ? [row[5]] : [row[5], row[6]]
        pars = [REFERENCE_COMPONENTS[String(name)] for name in names]
        n = length(pars)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kk = zeros(n, n)
        if n == 2
            kk[1, 2] = parse(Float64, row[7])
            kk[2, 1] = kk[1, 2]
        end
        s = evaluate_state(
            T, P, x, [p.m for p in pars], [p.sigma for p in pars],
            [p.epsilon for p in pars], [p.mass for p in pars], kk, "stable"
        )
        rho_ref = parse(Float64, row[8])
        Z_ref = parse(Float64, row[10])
        A_ref = parse(Float64, row[11])
        H_ref = parse(Float64, row[12])
        S_ref = parse(Float64, row[13])
        # The public entropy is relative to the ideal gas at the same
        # temperature and density, so H - T*S = A + R*T*(Z - 1).
        identity = H_ref - T * S_ref -
                   (A_ref + R * T * (Z_ref - 1.0))
        if s.converged
            errors = (
                s.rho_mol_m3 - rho_ref,
                s.Z - Z_ref,
                s.Ares_J_mol - A_ref,
                s.Hres_J_mol - H_ref,
                s.Sres_J_mol_K - S_ref
            )
            # Half of each displayed last digit, with a small allowance
            # for floating arithmetic. This is a diagnostic, not a fit.
            tolerances = (0.0050001, 0.000050001, 0.000050001,
                          0.0050001, 0.000050001)
            rounded = all(abs(errors[i]) <= tolerances[i] for i in 1:5)
            println(join((id, true, errors..., identity, rounded), ','))
        else
            println(join((id, false, NaN, NaN, NaN, NaN, NaN, identity, false), ','))
            println(stderr, id, ": ", s.message)
        end
    end
end

compare_public_reference()