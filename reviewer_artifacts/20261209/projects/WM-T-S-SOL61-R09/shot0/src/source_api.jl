const SOURCE_DATABASE = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
                                "COMPOUNDS_DATA_PC-SAFT_withASSO.data")
const SOURCE_INTERACTIONS = joinpath(@__DIR__, "..", "DATABASE_PCSAFT",
                                    "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")

function read_database_pcsaft(q::NamedTuple)
    compound_path = get(q, :compound_file, SOURCE_DATABASE)
    interaction_path = get(q, :interaction_file, SOURCE_INTERACTIONS)
    compounds = NamedTuple[]
    names = Set{String}()
    for line in eachline(compound_path)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        f = split(text)
        length(f) >= 9 || throw(ArgumentError("compound row needs nine numeric/name fields"))
        name = String(f[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names, name)
        row = (
            name = name, molmass = parse(Float64, f[2]),
            numseg = parse(Float64, f[3]), segdiam = parse(Float64, f[4]),
            segenerg = parse(Float64, f[5]), assoflag = parse(Int, f[6]),
            assenerg = parse(Float64, f[7]), assvol = parse(Float64, f[8]),
            ref = join(f[9:end], " ")
        )
        all(z -> isfinite(z) && z > 0,
            (row.molmass, row.numseg, row.segdiam, row.segenerg)) ||
            throw(ArgumentError("invalid parameters for $name"))
        push!(compounds, row)
    end
    isempty(compounds) && throw(ArgumentError("empty compound database"))
    interactions = NamedTuple[]
    pairs = Set{Tuple{String,String}}()
    for line in eachline(interaction_path)
        text = strip(line)
        (isempty(text) || startswith(text, "#")) && continue
        f = split(text)
        length(f) >= 4 || throw(ArgumentError("interaction row needs two names, a, b"))
        n1, n2 = String(f[1]), String(f[2])
        pair = n1 <= n2 ? (n1, n2) : (n2, n1)
        pair in pairs && throw(ArgumentError("duplicate interaction pair $pair"))
        n1 == n2 && throw(ArgumentError("self interactions belong on the zero diagonal"))
        push!(pairs, pair)
        a, b = parse(Float64, f[3]), parse(Float64, f[4])
        all(isfinite, (a, b)) || throw(ArgumentError("nonfinite interaction coefficients"))
        push!(interactions, (name1 = n1, name2 = n2, a = a, b = b,
                             ref = length(f) > 4 ? join(f[5:end], " ") : ""))
    end
    return (compdatabase = compounds, compdatabase_interac = interactions,
            converged = true)
end

function _lookup_species(species, database)
    names = strip.(String.(collect(species)))
    !isempty(names) || throw(ArgumentError("species must not be empty"))
    rows = NamedTuple[]
    for name in names
        index = findfirst(row -> row.name == name, database)
        index === nothing && throw(ArgumentError("species $name is absent from the selected source database"))
        push!(rows, database[index])
    end
    return names, rows
end

function extract_species_prop(q::NamedTuple)
    db = read_database_pcsaft(q)
    _, rows = _lookup_species(q.species, db.compdatabase)
    # Preserve the source extraction routine's deliberately undefined fields.
    props = [(name = r.name, x = -99.0, molmass = r.molmass,
              numseg = r.numseg, segdiam = r.segdiam, segenerg = r.segenerg,
              assoflag = -99, assenerg = -99.0, assvol = -99.0) for r in rows]
    return (species_prop = props, converged = true)
end

function _named_parameters(q, T)
    db = read_database_pcsaft(q)
    names, rows = _lookup_species(q.species, db.compdatabase)
    length(unique(names)) == length(names) ||
        throw(ArgumentError("source-name interfaces require distinct species names"))
    any(r -> r.assoflag != 0, rows) &&
        throw(ArgumentError("association terms are unfinished in the source and unsupported"))
    x = _composition(q.x)
    length(x) == length(rows) || throw(ArgumentError("species and x lengths differ"))
    K = zeros(length(rows), length(rows))
    if hasproperty(q, :kij)
        K = Matrix{Float64}(q.kij)
    else
        for i in eachindex(names), j in (i + 1):length(names)
            index = findfirst(r ->
                (r.name1 == names[i] && r.name2 == names[j]) ||
                (r.name1 == names[j] && r.name2 == names[i]),
                db.compdatabase_interac)
            index === nothing &&
                throw(ArgumentError("missing source interaction for $(names[i]) / $(names[j])"))
            row = db.compdatabase_interac[index]
            K[i, j] = K[j, i] = row.a + row.b * 1e-4 * T
        end
    end
    return _parameters(x, [r.numseg for r in rows], [r.segdiam for r in rows],
                       [r.segenerg for r in rows], [1000r.molmass for r in rows], K)
end

function _source_phase(q)
    phase = String(q.phase)
    phase in ("liquid", "vapor") ||
        throw(ArgumentError("source phase must be liquid or vapor"))
    return phase
end

function _native(s)
    return merge(s, (
        P = s.P_Pa, Psaft = s.P_Pa, T = s.T_K, rho = s.rho_kg_m3,
        Z = s.Z, ares = s.Ares_J_mol, a_res = s.Ares_J_mol,
        ln_phi_k = s.lnphi, muskT_k = s.muskT_k
    ))
end

function pcsaft_PT(q::NamedTuple)
    T, P = _positive(q.T_K, "T_K"), _positive(q.P_Pa, "P_Pa")
    p = _named_parameters(q, T)
    phase = _source_phase(q)
    s = _state_PT(T, P, p, phase)
    if !s.converged
        return merge(_native(s), (hressRT = NaN, hressRT_legacy = NaN))
    end
    # Preserve the original optional enthalpy calculation separately.
    # Source froze kij at T while solving densities at constant P for T +/- 1e-4 T.
    h = 1e-4 * T
    s1 = _state_PT(T - h, P, p, phase)
    s2 = _state_PT(T + h, P, p, phase)
    legacy = s1.converged && s2.converged ?
             -(s2.Ares_J_mol - s1.Ares_J_mol) / (2h * R) + s.Z - 1 : NaN
    return merge(_native(s), (
        hressRT = s.Hres_J_mol / (R * T),
        hressRT_legacy = legacy,
        legacy_enthalpy_converged = s1.converged && s2.converged
    ))
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_rhoT(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    rho = _positive(q.rho_kg_m3, "rho_kg_m3")
    _source_phase(q)
    p = _named_parameters(q, T)
    n = rho / sum(p.x .* p.mass)
    return _native(_state_at_density(T, n, p))
end

function P_pcsaft_rho(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    rho = _positive(q.rho_kg_m3, "rho_kg_m3")
    p = _named_parameters(q, T)
    n = rho / sum(p.x .* p.mass)
    return _native(_state_at_density(T, n, p))
end

function P_pcsaft_eta(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    eta = _positive(q.eta, "eta")
    eta < MAX_ETA || throw(DomainError(eta, "eta exceeds closest packing"))
    p = _named_parameters(q, T)
    n = eta / _eta_scale(T, p)
    return _native(_state_at_density(T, n, p))
end

function _temperature_pressure(q, T, rho)
    p = _named_parameters(q, T)
    n = rho / sum(p.x .* p.mass)
    eta = n * _eta_scale(T, p)
    0 < eta < MAX_ETA || return NaN
    return _pressure(T, n, p).P
end

function pcsaft_Prho(q::NamedTuple)
    P = _positive(q.P_Pa, "P_Pa")
    rho = _positive(q.rho_kg_m3, "rho_kg_m3")
    _source_phase(q)
    seed = _positive(get(q, :T_guess_K, 273.0), "T_guess_K")
    # Read and validate names/pairs even if all subsequent trial densities fail.
    p0 = _named_parameters(q, seed)
    temperatures = sort!(unique!(vcat(
        seed .* (10.0 .^ collect(range(-4, 4; length = 321))), [seed]
    )))
    roots = Float64[]
    previous_T = temperatures[1]
    previous_f = _temperature_pressure(q, previous_T, rho) - P
    for T in temperatures[2:end]
        f = _temperature_pressure(q, T, rho) - P
        if isfinite(f) && isfinite(previous_f)
            if f == 0
                push!(roots, T)
            elseif previous_f == 0
                push!(roots, previous_T)
            elseif signbit(f) != signbit(previous_f)
                lo, hi = previous_T, T
                flo = previous_f
                candidate = NaN
                for iteration in 1:100
                    mid = (lo + hi) / 2
                    fm = _temperature_pressure(q, mid, rho) - P
                    if !isfinite(fm)
                        break
                    elseif abs(fm) < 1e-9 * P
                        candidate = mid
                        break
                    elseif signbit(fm) == signbit(flo)
                        lo, flo = mid, fm
                    else
                        hi = mid
                    end
                end
                isfinite(candidate) && push!(roots, candidate)
            end
        end
        previous_T, previous_f = T, f
    end
    if isempty(roots)
        return _native(_failure(length(p0.x), "no temperature root in T_guess_K * [1e-4,1e4]"))
    end
    T = roots[argmin(abs.(log.(roots ./ seed)))]
    p = _named_parameters(q, T)
    n = rho / sum(p.x .* p.mass)
    return _native(_state_at_density(T, n, p))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    s = pcsaft_PT(q)
    s1 = pcsaft_PT(merge(q, (T_K = T * (1 - 1e-4),)))
    s2 = pcsaft_PT(merge(q, (T_K = T * (1 + 1e-4),)))
    ok = s.converged && s1.converged && s2.converged
    a = ok ? -(s2.rho - s1.rho) / (2e-4 * T * s.rho) : NaN
    return (alpha_V = a, converged = ok && isfinite(a),
            message = ok ? "ok" : "a perturbed PT state failed")
end

function cpcv_ssound(q::NamedTuple)
    T = _positive(q.T_K, "T_K")
    P = _positive(q.P_Pa, "P_Pa")
    phase = _source_phase(q)
    p = _named_parameters(q, T)
    cpideal = sum(p.x[i] * _cp0(String(q.species[i]), T) for i in eachindex(p.x))
    s = _state_PT(T, P, p, phase)
    if !s.converged
        return (rho = NaN, Cp = NaN, Cv = NaN, ssound = NaN,
                converged = false, message = s.message)
    end
    hT = T * 1e-3
    rho = s.rho_kg_m3
    hr = rho * 1e-3
    function at(temp, density)
        pp = _named_parameters(q, temp)
        nn = density / sum(pp.x .* pp.mass)
        _check_density(temp, nn, pp)
        pr = _pressure(temp, nn, pp)
        return (P = pr.P, A = R * temp * pr.a)
    end
    tm, tp = at(T - hT, rho), at(T + hT, rho)
    rm, rp = at(T, rho - hr), at(T, rho + hr)
    A_TT = (tp.A - 2s.Ares_J_mol + tm.A) / hT^2
    P_rho = (rp.P - rm.P) / (2hr)
    P_T = (tp.P - tm.P) / (2hT)
    k_T = inv(rho * P_rho)
    alpha = k_T * P_T
    Cv = cpideal - R - T * A_TT
    # Source behavior: arithmetic mean, rather than mole-fraction weighted mass.
    mean_source = sum(p.mass) / length(p.mass)
    mean_physical = sum(p.x .* p.mass)
    Cp = Cv + T * alpha^2 / k_T / rho * mean_source
    Cp_corrected = Cv + T * alpha^2 / k_T / rho * mean_physical
    sound2 = Cp / Cv / k_T / rho
    sound2_corrected = Cp_corrected / Cv / k_T / rho
    ok = all(isfinite, (Cp, Cv, k_T, alpha, sound2)) &&
         k_T > 0 && Cv > 0 && Cp > 0 && sound2 > 0
    return (
        rho = rho, Cp = Cp, Cv = Cv, ssound = ok ? sqrt(sound2) : NaN,
        Cp_corrected = Cp_corrected,
        ssound_corrected = sound2_corrected > 0 && Cv > 0 && k_T > 0 ?
                           sqrt(sound2_corrected) : NaN,
        Cp0_idealgas = cpideal, k_T = k_T, alpha = alpha,
        converged = ok,
        message = ok ? "ok" : "nonpositive heat capacity/compressibility or nonfinite derivative"
    )
end

function univ_cst(q::NamedTuple)
    return (a = copy(transpose(UA)), b = copy(transpose(UB)), converged = true)
end

function intext_linear(q::NamedTuple)
    x, y = _vec(q.x_grid), _vec(q.y_grid)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation grids require matching lengths of at least two"))
    all(isfinite, x) && all(isfinite, y) && all(diff(x) .> 0) ||
        throw(ArgumentError("interpolation grid must be finite and strictly increasing"))
    x0 = Float64(q.x0)
    isfinite(x0) || throw(ArgumentError("x0 must be finite"))
    i = clamp(searchsortedlast(x, x0), 1, length(x) - 1)
    slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    y0 = y[i] + slope * (x0 - x[i])
    return (y0 = y0, dydx0 = slope, d2ydx20 = 0.0,
            extrapolated = x0 < first(x) || x0 > last(x), converged = true)
end

function resol_sys2x2(q::NamedTuple)
    A, B = Matrix{Float64}(q.A), _vec(q.B)
    size(A) == (2, 2) && length(B) == 2 ||
        throw(ArgumentError("resol_sys2x2 needs a 2 by 2 A and two-element B"))
    all(isfinite, A) && all(isfinite, B) ||
        throw(ArgumentError("linear system must be finite"))
    det = A[1, 1] * A[2, 2] - A[2, 1] * A[1, 2]
    if det == 0
        return (X = fill(NaN, 2), det = det, converged = false, message = "singular system")
    end
    X = [(B[1] * A[2, 2] - B[2] * A[1, 2]) / det,
         (A[1, 1] * B[2] - A[2, 1] * B[1]) / det]
    return (X = X, det = det, converged = all(isfinite, X), message = "ok")
end

function pcsaft_demo(q::NamedTuple)
    base = (species = ["N2", "CH4"], x = [0.2, 0.8], T_K = 90.0, P_Pa = 1.5e5)
    vapor = pcsaft_PT(merge(q, base, (phase = "vapor",)))
    liquid = pcsaft_PT(merge(q, base, (phase = "liquid",)))
    inverse = liquid.converged ?
              pcsaft_Prho(merge(q, base, (phase = "liquid", rho_kg_m3 = liquid.rho,
                                        T_guess_K = 90.0))) :
              _native(_failure(2, "liquid example failed"))
    return (vapor = vapor, liquid = liquid, inverse = inverse,
            ternary_example = "unsupported: C2H6 and its interaction rows are absent from the supplied source database",
            converged = vapor.converged && liquid.converged && inverse.converged)
end