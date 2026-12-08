module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404

const A0 = (
     0.9105631445,    0.6361281449,   2.6861347891,
   -26.547362491,    97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,    0.1860531159,  -2.5030047259,
    21.419793629,   -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,    0.4527842806,   0.5962700728,
    -1.7241829131,   -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,    2.2382791861,  -4.0025849485,
   -21.003576815,    26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,    0.6995095521,   3.8925673390,
   -17.215471648,   192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,   -0.2557574982,  -9.1558561530,
    20.642075974,   -38.804430052,   93.626774077,
   -29.666905585
)

_sigmoid(z) = z >= 0.0 ? inv(1.0 + exp(-z)) : exp(z) / (1.0 + exp(z))
_logit(p) = log(p / (1.0 - p))

function _normalized(v::AbstractVector)
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("all vector entries must be finite"))
    all(>=(0.0), w) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(w)
    s > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    w ./= s
    return w
end

function _validate_inputs(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xn = _normalized(x)
    n = length(xn)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch(
            "x, m, sigma_A, and epsilon_K must have equal lengths"
        ))
    all(isfinite, mv) && all(isfinite, sv) && all(isfinite, ev) ||
        throw(ArgumentError("component parameters must be finite"))
    all(>(0.0), mv) && all(>(0.0), sv) && all(>(0.0), ev) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))

    kv = Matrix{Float64}(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs, kv - transpose(kv)) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs, diag(kv)) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    Mv = nothing
    if molar_mass !== nothing
        Mv = Float64.(collect(molar_mass))
        length(Mv) == n ||
            throw(DimensionMismatch(
                "molar_mass_g_mol must contain n entries"
            ))
        all(isfinite, Mv) && all(>(0.0), Mv) ||
            throw(ArgumentError(
                "molar masses must be finite and positive"
            ))
    end

    return T, xn, mv, sv, ev, Mv, kv
end

function _eos_terms(T, rhoA, x, m, sigma, epsilon, kij)
    rhoA > 0.0 ||
        throw(DomainError(rhoA, "number density must be positive"))

    ncomp = length(x)
    d = similar(x)
    @inbounds for i in 1:ncomp
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = dot(x, m)
    sums = zeros(Float64, 4)
    @inbounds for i in 1:ncomp
        xm = x[i] * m[i]
        sums[1] += xm
        sums[2] += xm * d[i]
        sums[3] += xm * d[i]^2
        sums[4] += xm * d[i]^3
    end

    zeta = (pi / 6.0) .* rhoA .* sums
    z0, z1, z2, eta = zeta
    0.0 < eta < ETA_LIMIT ||
        throw(DomainError(
            eta, "packing fraction lies outside the PC-SAFT domain"
        ))
    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    @inbounds for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (
                       3.0 * z2 / om^2 +
                       6.0 * z2 * eta / om^3
                   ) +
                   q^2 * (
                       4.0 * z2^2 / om^3 +
                       6.0 * z2^2 * eta / om^4
                   )
    end

    Zhc = mbar * Zhs
    @inbounds for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (
        20.0 * eta - 27.0 * eta^2 +
        12.0 * eta^3 - 2.0 * eta^4
    ) / (om^2 * (2.0 - eta)^2)
    C1 = inv(1.0 + mbar * f1 + (1.0 - mbar) * f2)

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    @inbounds for j in 1:7
        ai[j] = A0[j] + q1 * A1[j] + q2 * A2[j]
        bi[j] = B0[j] + q1 * B1[j] + q2 * B2[j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0
    @inbounds for j in 1:7
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        d_eta_I1 += ai[j] * j * epow
        d_eta_I2 += bi[j] * j * epow
        epow *= eta
    end

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 + 12.0 * eta^2 -
            48.0 * eta + 40.0
        ) / (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    @inbounds for i in 1:ncomp, j in 1:ncomp
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) *
              (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += weight * eij / T
        mix2 += weight * (eij / T)^2
    end

    Zdisp = -2.0 * pi * rhoA * d_eta_I1 * mix1 -
            pi * rhoA * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    @inbounds for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhoA * I1 * mix1 -
            pi * rhoA * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    return (
        ares=ares,
        Z=Z,
        eta=eta,
        Zhc=Zhc,
        Zdisp=Zdisp,
        d=d,
        rhoA=rhoA
    )
end

function _rhoA_from_eta(T, eta, x, m, sigma, epsilon)
    dsum = 0.0
    @inbounds for i in eachindex(x)
        di = sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        dsum += x[i] * m[i] * di^3
    end
    return 6.0 * eta / (pi * dsum)
end

_rhomol_from_rhoA(rhoA) = rhoA * ANGSTROM3_PER_M3 / N_A
_rhoA_from_rhomol(rhomol) = rhomol * N_A / ANGSTROM3_PER_M3

function _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rhoA = _rhoA_from_eta(T, eta, x, m, sigma, epsilon)
    tr = _eos_terms(T, rhoA, x, m, sigma, epsilon, kij)
    rhomol = _rhomol_from_rhoA(rhoA)
    P = tr.Z * rhomol * R * T
    return tr, rhomol, P
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    try
        _, _, P = _state_at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )
        return P
    catch
        return NaN
    end
end

function _dimensionless_ares(
    T, rhomol, x, m, sigma, epsilon, kij
)
    rhoA = _rhoA_from_rhomol(rhomol)
    return _eos_terms(
        T, rhoA, x, m, sigma, epsilon, kij
    ).ares
end

function _mu_residual(T, rhomol, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = zeros(Float64, ncomp)
    a0 = _dimensionless_ares(
        T, rhomol, x, m, sigma, epsilon, kij
    )

    @inbounds for k in 1:ncomp
        h = min(2.0e-6, max(2.0e-8, 0.2 * x[k]))

        function extensive(delta)
            nk = copy(x)
            nk[k] += delta
            nt = sum(nk)
            nt > 0.0 || return NaN
            all(>=(0.0), nk) || return NaN
            xn = nk ./ nt
            return nt * _dimensionless_ares(
                T, rhomol * nt, xn, m, sigma, epsilon, kij
            )
        end

        if x[k] > h
            result[k] = (
                extensive(h) - extensive(-h)
            ) / (2.0 * h)
        else
            result[k] = (
                -3.0 * a0 +
                4.0 * extensive(h) -
                extensive(2.0 * h)
            ) / (2.0 * h)
        end
    end

    return result
end

function _lnphi(T, rhomol, x, m, sigma, epsilon, kij, Z)
    Z > 0.0 ||
        throw(DomainError(Z, "fugacity requires positive Z"))
    return _mu_residual(
        T, rhomol, x, m, sigma, epsilon, kij
    ) .- log(Z)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    lowgrid = exp.(
        range(log(1.0e-12), log(0.02), length=280)
    )
    highgrid = collect(
        range(0.02, ETA_LIMIT, length=850)
    )
    grid = sort!(unique!(vcat(lowgrid, highgrid)))
    roots = Float64[]

    previous_eta = grid[1]
    previous_f = _pressure_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    ) - Ptarget

    for index in 2:length(grid)
        current_eta = grid[index]
        current_f = _pressure_eta(
            T, current_eta, x, m, sigma, epsilon, kij
        ) - Ptarget

        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots, current_eta)
            elseif signbit(previous_f) != signbit(current_f)
                lo = previous_eta
                hi = current_eta
                flo = previous_f

                for _ in 1:100
                    mid = (lo + hi) / 2.0
                    fm = _pressure_eta(
                        T, mid, x, m, sigma, epsilon, kij
                    ) - Ptarget

                    if !isfinite(fm)
                        hi = mid
                        continue
                    end

                    if abs(fm) <= max(
                        1.0e-7, 2.0e-12 * Ptarget
                    )
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(flo) != signbit(fm)
                        hi = mid
                    else
                        lo = mid
                        flo = fm
                    end
                end

                push!(roots, (lo + hi) / 2.0)
            end
        end

        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) >
           1.0e-7 * max(1.0, abs(root))
            push!(distinct, root)
        end
    end

    return distinct
end

function _select_root(
    T, roots, x, m, sigma, epsilon, kij, phase
)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    bestroot = first(roots)
    bestg = Inf
    for eta in roots
        tr, _, _ = _state_at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )
        if tr.Z > 0.0
            gres = tr.ares + tr.Z - 1.0 - log(tr.Z)
            if gres < bestg
                bestg = gres
                bestroot = eta
            end
        end
    end

    return bestroot
end

function _caloric_properties(
    T, rhomol, x, m, sigma, epsilon, kij, tr
)
    hrel = 5.0e-5
    Tminus = T * (1.0 - hrel)
    Tplus = T * (1.0 + hrel)

    aminus = _dimensionless_ares(
        Tminus, rhomol, x, m, sigma, epsilon, kij
    )
    aplus = _dimensionless_ares(
        Tplus, rhomol, x, m, sigma, epsilon, kij
    )
    dadt = (aplus - aminus) / (Tplus - Tminus)

    Ares = R * T * tr.ares
    Hres = R * T * (-T * dadt + tr.Z - 1.0)
    Sres = -R * (T * dadt + tr.ares)

    return Ares, Hres, Sres
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xn, mv, sv, ev, _, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and positive"
        ))

    try
        tr = _eos_terms(
            T, _rhoA_from_rhomol(rho),
            xn, mv, sv, ev, kv
        )
        P = tr.Z * rho * R * T
        valid = isfinite(P) &&
                isfinite(tr.Z) &&
                isfinite(tr.ares) &&
                P > 0.0 &&
                tr.Z > 0.0

        return (
            P_Pa=P,
            Z=tr.Z,
            Ares_J_mol=R * T * tr.ares,
            eta=tr.eta,
            converged=valid
        )
    catch
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            eta=NaN,
            converged=false
        )
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xn, mv, sv, ev, Mv, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError(
            "pressure must be finite and positive"
        ))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    roots = _density_roots(
        T, P, xn, mv, sv, ev, kv
    )
    eta = _select_root(
        T, roots, xn, mv, sv, ev, kv, phase_name
    )

    if eta === nothing
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xn)),
            phi=fill(NaN, length(xn)),
            eta=NaN,
            pressure_residual=NaN,
            converged=false
        )
    end

    try
        tr, rhomol, Pcalc = _state_at_eta(
            T, eta, xn, mv, sv, ev, kv
        )
        lnphi = _lnphi(
            T, rhomol, xn, mv, sv, ev, kv, tr.Z
        )
        Ares, Hres, Sres = _caloric_properties(
            T, rhomol, xn, mv, sv, ev, kv, tr
        )

        Mbar_kg_mol = dot(xn, Mv) / 1000.0
        residual = abs(Pcalc - P) / P
        valid = all(isfinite, lnphi) &&
                all(isfinite, (Ares, Hres, Sres)) &&
                tr.Z > 0.0 &&
                residual <= 1.0e-8

        return (
            rho_mol_m3=rhomol,
            rho_kg_m3=rhomol * Mbar_kg_mol,
            Z=tr.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=exp.(lnphi),
            eta=tr.eta,
            pressure_residual=residual,
            converged=valid
        )
    catch
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xn)),
            phi=fill(NaN, length(xn)),
            eta=NaN,
            pressure_residual=NaN,
            converged=false
        )
    end
end

function _decode_bubble_variables(u)
    sv = clamp(
        _sigmoid(u[2]), 1.0e-12, 1.0 - 1.0e-12
    )
    etaV = ETA_LIMIT * sv

    sl = clamp(
        _sigmoid(u[1]), 1.0e-12, 1.0 - 1.0e-12
    )
    etaL = etaV + (ETA_LIMIT - etaV) * sl

    y1 = clamp(
        _sigmoid(u[3]), 1.0e-12, 1.0 - 1.0e-12
    )

    return etaL, etaV, y1
end

function _encode_bubble_variables(etaL, etaV, y1)
    qv = clamp(
        etaV / ETA_LIMIT, 1.0e-10, 1.0 - 1.0e-10
    )
    ql = clamp(
        (etaL - etaV) / (ETA_LIMIT - etaV),
        1.0e-10, 1.0 - 1.0e-10
    )

    return [
        _logit(ql),
        _logit(qv),
        _logit(clamp(y1, 1.0e-10, 1.0 - 1.0e-10))
    ]
end

function _bubble_residual(
    u, T, x, m, sigma, epsilon, kij;
    details=false
)
    try
        etaL, etaV, y1 = _decode_bubble_variables(u)
        y = [y1, 1.0 - y1]

        trL, rhoL, PL = _state_at_eta(
            T, etaL, x, m, sigma, epsilon, kij
        )
        trV, rhoV, PV = _state_at_eta(
            T, etaV, y, m, sigma, epsilon, kij
        )

        PL > 0.0 && PV > 0.0 &&
        trL.Z > 0.0 && trV.Z > 0.0 ||
            throw(DomainError(
                (PL, PV), "nonpositive phase pressure"
            ))

        lnphiL = _lnphi(
            T, rhoL, x, m, sigma, epsilon, kij, trL.Z
        )
        lnphiV = _lnphi(
            T, rhoV, y, m, sigma, epsilon, kij, trV.Z
        )

        residual = [
            log(PL / PV),
            log(x[1]) + lnphiL[1] + log(PL) -
                log(y[1]) - lnphiV[1] - log(PV),
            log(x[2]) + lnphiL[2] + log(PL) -
                log(y[2]) - lnphiV[2] - log(PV)
        ]

        all(isfinite, residual) ||
            throw(DomainError(residual))

        if details
            return residual, (
                etaL=etaL,
                etaV=etaV,
                y=y,
                rhoL=rhoL,
                rhoV=rhoV,
                PL=PL,
                PV=PV,
                lnphiL=lnphiL,
                lnphiV=lnphiV
            )
        end

        return residual
    catch
        residual = fill(1.0e8, 3)
        return details ? (residual, nothing) : residual
    end
end

function _newton_bubble(
    start, T, x, m, sigma, epsilon, kij
)
    u = copy(start)
    best_u = copy(u)
    best_norm = Inf

    for _ in 1:120
        r = _bubble_residual(
            u, T, x, m, sigma, epsilon, kij
        )
        nr = maximum(abs, r)
        etaL, etaV, _ = _decode_bubble_variables(u)
        separated = etaL > 1.02 * etaV

        if separated && nr < best_norm
            best_norm = nr
            best_u .= u
        end

        if separated && nr < 2.0e-9
            return u, true, nr
        end

        nr >= 1.0e7 && break

        J = zeros(Float64, 3, 3)
        for j in 1:3
            h = 2.0e-5 * (1.0 + abs(u[j]))
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h

            rp = _bubble_residual(
                up, T, x, m, sigma, epsilon, kij
            )
            rm = _bubble_residual(
                um, T, x, m, sigma, epsilon, kij
            )
            J[:, j] .= (rp .- rm) ./ (2.0 * h)
        end

        step = try
            -(J \ r)
        catch
            break
        end

        all(isfinite, step) || break
        stepnorm = norm(step)
        if stepnorm > 4.0
            step .*= 4.0 / stepnorm
        end

        accepted = false
        scale = 1.0
        for _ in 1:28
            trial = clamp.(
                u .+ scale .* step, -30.0, 30.0
            )
            rt = _bubble_residual(
                trial, T, x, m, sigma, epsilon, kij
            )

            if maximum(abs, rt) < nr
                u .= trial
                accepted = true
                break
            end
            scale *= 0.5
        end

        accepted || break
    end

    return best_u, best_norm < 2.0e-8, best_norm
end

function _bubble_guesses(x1)
    guesses = NTuple{3, Float64}[]

    packing_pairs = (
        (0.36, 0.004),
        (0.36, 0.005),
        (0.34, 0.003),
        (0.38, 0.006),
        (0.40, 0.008),
        (0.34, 0.020),
        (0.44, 0.015),
        (0.30, 0.040),
        (0.46, 0.002),
        (0.28, 0.080),
        (0.50, 0.030),
        (0.38, 0.120),
        (0.42, 0.004),
        (0.32, 0.012),
        (0.44, 0.060),
        (0.34, 0.100),
        (0.46, 0.140),
        (0.38, 0.180)
    )

    enrichment = (
        0.50, 0.65, 0.75, 0.80, 0.825,
        0.85, 0.875, 0.90, 0.93, 0.96, 0.98
    )

    for f in enrichment
        yhigh = clamp(
            x1 + f * (1.0 - x1),
            1.0e-8,
            1.0 - 1.0e-8
        )
        for (etaL, etaV) in packing_pairs
            push!(guesses, (etaL, etaV, yhigh))
        end
    end

    # Also cover component orderings in which component one is the
    # less volatile species.
    for f in (0.25, 0.50, 0.75, 0.90)
        ylow = clamp(
            x1 * (1.0 - f),
            1.0e-8,
            1.0 - 1.0e-8
        )
        for (etaL, etaV) in packing_pairs
            push!(guesses, (etaL, etaV, ylow))
        end
    end

    return guesses
end

function _phase_consistent_bubble(
    T, x, m, sigma, epsilon, kij, detail
)
    P = sqrt(detail.PL * detail.PV)
    rootsL = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    rootsV = _density_roots(
        T, P, detail.y, m, sigma, epsilon, kij
    )

    isempty(rootsL) && return false
    isempty(rootsV) && return false

    etaL_root = last(rootsL)
    etaV_root = first(rootsV)

    tolL = 2.0e-5 + 2.0e-4 * abs(detail.etaL)
    tolV = 2.0e-5 + 2.0e-4 * abs(detail.etaV)

    return abs(detail.etaL - etaL_root) <= tolL &&
           abs(detail.etaV - etaV_root) <= tolV
end

function _accepted_bubble_solution(
    u, T, x, m, sigma, epsilon, kij
)
    residual, detail = _bubble_residual(
        u, T, x, m, sigma, epsilon, kij;
        details=true
    )
    detail === nothing && return false

    return maximum(abs, residual) < 2.0e-8 &&
           detail.rhoL > 1.02 * detail.rhoV &&
           _phase_consistent_bubble(
               T, x, m, sigma, epsilon, kij, detail
           )
end

function _solve_bubble_composition(
    T, x, m, sigma, epsilon, kij;
    warm_start=nothing
)
    if warm_start !== nothing
        u, ok, _ = _newton_bubble(
            warm_start, T, x, m, sigma, epsilon, kij
        )
        if ok && _accepted_bubble_solution(
            u, T, x, m, sigma, epsilon, kij
        )
            return u
        end
    end

    for guess in _bubble_guesses(x[1])
        etaL, etaV, y1 = guess
        etaL > etaV || continue

        start = _encode_bubble_variables(
            etaL, etaV, y1
        )
        u, ok, _ = _newton_bubble(
            start, T, x, m, sigma, epsilon, kij
        )

        if ok && _accepted_bubble_solution(
            u, T, x, m, sigma, epsilon, kij
        )
            return u
        end
    end

    return nothing
end

function _continuation_bubble(
    T, target_x, m, sigma, epsilon, kij
)
    target = target_x[1]
    anchors = sort(
        [0.25, 0.30, 0.35, 0.40, 0.50, 0.65, 0.80],
        by=a -> abs(a - target)
    )

    for anchor in anchors
        abs(anchor - target) < 1.0e-12 && continue
        xa = [anchor, 1.0 - anchor]
        u = _solve_bubble_composition(
            T, xa, m, sigma, epsilon, kij
        )
        u === nothing && continue

        steps = max(
            2,
            ceil(Int, abs(anchor - target) / 0.005)
        )
        successful = true

        for step_index in 1:steps
            fraction = step_index / steps
            x1 = anchor + fraction * (target - anchor)
            xc = [x1, 1.0 - x1]

            candidate, ok, _ = _newton_bubble(
                u, T, xc, m, sigma, epsilon, kij
            )

            if ok && _accepted_bubble_solution(
                candidate, T, xc, m, sigma, epsilon, kij
            )
                u = candidate
                continue
            end

            candidate = _solve_bubble_composition(
                T, xc, m, sigma, epsilon, kij;
                warm_start=u
            )
            if candidate === nothing
                successful = false
                break
            end
            u = candidate
        end

        if successful && _accepted_bubble_solution(
            u, T, target_x, m, sigma, epsilon, kij
        )
            return u
        end
    end

    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing pressure
equality and both component-fugacity equalities.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, _, kv = _validate_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(>(0.0), x) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    solution = _solve_bubble_composition(
        T, x, mv, sv, ev, kv
    )

    if solution === nothing
        solution = _continuation_bubble(
            T, x, mv, sv, ev, kv
        )
    end

    if solution === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            pressure_residual=NaN,
            fugacity_residual=NaN,
            converged=false
        )
    end

    residual, detail = _bubble_residual(
        solution, T, x, mv, sv, ev, kv;
        details=true
    )

    if detail === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            pressure_residual=NaN,
            fugacity_residual=NaN,
            converged=false
        )
    end

    pressure = sqrt(detail.PL * detail.PV)
    pressure_error =
        abs(detail.PL - detail.PV) / pressure
    fugacity_error =
        maximum(abs, residual[2:3])
    distinct =
        detail.rhoL > 1.02 * detail.rhoV
    phase_consistent = _phase_consistent_bubble(
        T, x, mv, sv, ev, kv, detail
    )

    converged =
        maximum(abs, residual) < 2.0e-8 &&
        pressure_error < 1.0e-7 &&
        fugacity_error < 1.0e-7 &&
        distinct &&
        phase_consistent &&
        all(isfinite, detail.y) &&
        abs(sum(detail.y) - 1.0) < 1.0e-12

    return (
        P_Pa=pressure,
        y_vapor=detail.y ./ sum(detail.y),
        rho_liquid_mol_m3=detail.rhoL,
        rho_vapor_mol_m3=detail.rhoV,
        pressure_residual=pressure_error,
        fugacity_residual=fugacity_error,
        converged=converged
    )
end

end