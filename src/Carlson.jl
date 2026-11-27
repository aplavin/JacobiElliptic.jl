module CarlsonAlg
# elliptic integrals of 1st/2nd/3rd kind
export E, F, K, Pi

# matlab compatible
export ellipj, ellipke

@inline function _sqrt(x::Union{Float32,Float64})
    return Core.Intrinsics.sqrt_llvm(x)
end
@inline _sqrt(x) = sqrt(x)  # generic fallback (e.g. BigFloat)

include("jacobi.jl")
include("slatec.jl")

_zero(T) = zero(T)
_one(T) = one(T)
function _isequals(A, B)
    return A == B
end

# assumes 0 ≤ m ≤ 1
@inline function rawF(sinphi::A, cosphi2::A, m::B) where {A,B}
    T = promote_type(A, B)
    oneT = _one(T)
    drf, ierr = DRF(cosphi2, muladd(m, cosphi2, oneT - m), oneT)
    ierr == 0 || return T(NaN)
    sinphi * drf
end

@inline function _F(phi::A, m::B) where {A,B}
    T = promote_type(A, B)

    (isnan(phi) || isnan(m)) && return T(NaN)
    #(m < 0 || m > 1) && throw(DomainError(m, "argument m not in [0,1]"))
    _isequals(m, 1) && _isequals(phi, T(π / 2)) && return T(Inf)
    if abs(phi) > T(π / 2)
        # Abramowitz & Stegun (17.4.3)
        phi2 = phi + T(π / 2)
        s, c = sincos(mod(phi2, T(π)))
        return 2 * fld(phi2, T(π)) * K(m) - rawF(c, s^2, m)
    end
    sinphi, cosphi = sincos(phi)
    return rawF(sinphi, cosphi^2, m)
end

"""
``F(\\varphi |\\, m) = \\int_0^{\\varphi}\\frac{d\\theta}{\\sqrt{1-m\\sin(\\theta)^2}}.``

Returns the incomplete elliptic integral of the first kind.

# Arguments

- `φ` : Amplitude
- `m` : Elliptic parameter 
"""
function F(φ::A, m::B) where {A,B}
    T = promote_type(A, B)
    oneT = one(T)
    if m > 1
        ## Abramowitz & Stegum*(17.4.15)
        m12 = _sqrt(m)
        theta = asin(m12 * sin(φ))
        signθ = sign(theta)
        absθ = abs(theta)
        return signθ / m12 * _F(absθ, inv(m))
    elseif m < 0
        # Abramowitz & Stegum*(17.4.17)
        n = -m
        one_plus_n = oneT + n
        m12 = inv(_sqrt(one_plus_n))
        m1m = n / one_plus_n
        newφ = T(π / 2) - φ
        signφ = sign(newφ)
        absφ = abs(newφ)
        return (m12 * K(m1m) - signφ * m12 * _F(absφ, m1m))
    end
    absφ = abs(φ)
    signφ = sign(φ)
    return signφ * _F(absφ, m)
end

function K(m::T) where {T}
    oneT = one(T)
    if isnan(m)
        return T(NaN)
    elseif m < zero(T)
        # Transformation for m < 0
        m_abs = -m
        one_plus_m_abs = m_abs + oneT
        m_transformed = m_abs / one_plus_m_abs
        k_trans = K(m_transformed)
        sqrt_factor = _sqrt(one_plus_m_abs)
        k_result = k_trans / sqrt_factor
        return k_result
    elseif m > oneT
        # Reciprocal modulus transformation for m > 1
        k = _sqrt(m)
        k_inv = inv(k)
        m_inv = inv(m)
        k_complete = K(m_inv)
        k_transformed = k_inv * k_complete
        return k_transformed
    elseif m == oneT
        return T(Inf)
    else
        # 0 ≤ m < 1
        drf, ierr = DRF(_zero(T), oneT - m, _one(T))
        ierr == 0 || return T(NaN)
        return drf
    end
end

"""
``E(\\varphi|\\, m) = \\int_0^{\\varphi}d\\theta \\sqrt{1-m\\sin(\\theta)^2}.``

Returns the incomplete elliptic integral of the second kind.

# Arguments

- `φ` : Amplitude
- `m` : Elliptic parameter

"""
function E(phi::A, m::B) where {A,B}
    T = promote_type(A, B)
    (isnan(phi) || isnan(m)) && return T(NaN)
    #if !(0 ≤ m ≤ 1) throw(DomainError(m, "argument m not in [0,1]")) end
    if 2abs(phi) > T(π)
        phi2 = phi + T(π / 2)
        return 2fld(phi2, T(π)) * E(m) - _E(cos(mod(phi2, T(π))), m)
    end
    _E(sin(phi), m)
end

@inline function _E(sinphi::A, m::B) where {A,B}
    T = promote_type(A, B)
    oneT = one(T)
    inv3 = T(1 / 3)
    if m > one(T)
        minv = inv(m)
        m12 = _sqrt(m)
        sinalpha = m12 * sinphi
        sinalpha2 = sinalpha * sinalpha
        cosalpha2 = oneT - sinalpha2
        yalpha = muladd(-minv, sinalpha2, oneT)

        drf, ierr1 = DRF(cosalpha2, yalpha, _one(T))
        drd, ierr2 = DRD(cosalpha2, yalpha, _one(T))

        if ierr1 == ierr2 == 0
            return sinalpha * muladd(-sinalpha2 * inv3, drd, drf) / m12
        elseif ierr1 == ierr2 == 2
            # 2 - (1+m)*sinphi2 < tol
            return sinphi
        else
            return T(NaN)
        end
    else
        sinphi2 = sinphi * sinphi
        cosphi2 = oneT - sinphi2
        y = muladd(-m, sinphi2, oneT)
        drf, ierr1 = DRF(cosphi2, y, _one(T))
        drd, ierr2 = DRD(cosphi2, y, _one(T))

        if ierr1 == ierr2 == 0
            return sinphi * muladd(-m * sinphi2 * inv3, drd, drf)
        elseif ierr1 == ierr2 == 2
            # 2 - (1+m)*sinphi2 < tol
            return sinphi
        else
            return T(NaN)
        end
    end
end

"""
`ellipke(m::Real)`
returns `(K(m), E(m))` for scalar `0 ≤ m ≤ 1`
"""
function ellipke(m::T) where {T}
    oneT = one(T)
    if isnan(m)
        return (T(NaN), T(NaN))
    elseif m < zero(T)
        # Transformation for m < 0
        m_abs = -m
        one_plus_m_abs = m_abs + oneT
        m_transformed = m_abs / one_plus_m_abs
        k_trans, e_trans = ellipke(m_transformed)
        sqrt_factor = _sqrt(one_plus_m_abs)
        k_result = k_trans / sqrt_factor
        e_result = e_trans * sqrt_factor
        return (k_result, e_result)
    elseif m > oneT
        # Reciprocal modulus transformation for m > 1
        k = _sqrt(m)
        k_inv = inv(k)
        m_inv = inv(m)
        k_complete, e_complete = ellipke(m_inv)
        k_transformed = k_inv * k_complete
        e_transformed = k * (e_complete - (1 - m_inv) * k_complete)
        return (k_transformed, e_transformed)
    elseif m == oneT
        return (T(Inf), oneT)
    else
        # 0 ≤ m < 1
        inv3 = T(1 / 3)
        y = oneT - m
        drf, ierr1 = DRF(_zero(T), y, _one(T))
        drd, ierr2 = DRD(_zero(T), y, _one(T))
        (ierr1 == 0 && ierr2 == 0) || return (T(NaN), T(NaN))
        return (drf, muladd(-m * inv3, drd, drf))
    end
end

E(m) = ellipke(m)[2]

@inline function _Pi(n::A, sinphi::B, m::C) where {A,B,C}
    T = promote_type(A, B, C)
    (isnan(n) || isnan(sinphi) || isnan(m)) && return T(NaN)
    #!(0 ≤ m ≤ 1) && throw(DomainError(m, "argument m not in [0,1]"))
    #sinphi = sin(phi)
    oneT = _one(T)
    sinphi2 = sinphi ^ 2
    cosphi2 = oneT - sinphi2
    y = muladd(-m, sinphi2, oneT)
    p = muladd(-n, sinphi2, oneT)
    drf, ierr1, drj, ierr2 = DRFJ(cosphi2, y, oneT, p)

    if ierr1 == 0 && ierr2 == 0
        return sinphi * muladd(n * sinphi2 / 3, drj, drf)
    elseif ierr1 == 2 && ierr2 == 2
        # 2 - (1+m)*sinphi2 < tol
        return T(Inf)
    elseif ierr1 == 0 && ierr2 == 2
        # 1 - n*sinphi2 < tol
        return T(Inf)
    end
    return T(NaN)
end

@inline function _Pi_n_le_one(n::A, φ::B, m::C) where {A,B,C}
    T = promote_type(A, B, C)
    if 2abs(φ) > T(π)
        phi2 = φ + T(π / 2)
        return 2fld(phi2, T(π)) * Pi(n, m) - _Pi(n, cos(mod(phi2, T(π))), m)
    end
    return _Pi(n, sin(φ), m)
end

"""
``\\Pi (n;\\varphi \\,|\\,m)=\\int _{0}^{\\sin \\varphi }{\\frac {1}{1-nt^{2}}}{\\frac {dt}{\\sqrt {\\left(1-mt^{2}\\right)\\left(1-t^{2}\\right)}}}.``

Returns the incomplete elliptic integral of the third kind.

# Arguments

- `n` : Characteristic
- `φ` : Amplitude
- `m` : Elliptic parameter
"""
function Pi(n::A, φ::B, m::C) where {A,B,C}
    T = promote_type(A, B, C)
    oneT = one(T)

    if m < zero(T) # Imaginary modulus transformation https://dlmf.nist.gov/19.7#iii
        mc = oneT - m
        imc = inv(mc)
        mN = -m * imc
        sinφ = sin(φ)
        sinφ2 = sinφ * sinφ
        φN = asin(_sqrt(mc / muladd(-m, sinφ2, oneT)) * sinφ)

        nN = (n - m) * imc

        return _sqrt(imc) / nN * (mN * F(φN, mN) + imc * n * Pi(nN, φN, mN))
    end # https://link.springer.com/book/10.1007/978-3-642-65138-0 117.01
    if n > one(T)
        nc = oneT - n
        sinφ, cosφ = sincos(φ)
        sinφ2 = sinφ * sinφ
        t1 = sinφ / (cosφ * _sqrt(muladd(-m, sinφ2, oneT)))
        h1 = nc * (n−m) / n
        n1 = m / n
        return (FukushimaT(t1, h1) - _Pi_n_le_one(n1, φ, m) + F(φ, m))
    end
    return _Pi_n_le_one(n, φ, m)
end

#https://doi.org/T(10).1016/j.cam.2011.1107
"""
``\\Pi(n|\\,m)=\\int_{0}^{1 }{\\frac{1}{1-nt^{2}}}{\\frac{dt}{\\sqrt{\\left(1-mt^{2}\\right)\\left(1-t^{2}\\right)}}}.``

Returns the complete elliptic integral of the third kind.

# Arguments

- `n` : Characteristic
- `m` : Elliptic parameter
"""
function Pi(n::A, m::B) where {A,B}
    T = promote_type(A, B)
    oneT = one(T)
    zeroT = zero(T)
    m > oneT && return T(NaN) #Complex Branch
    n > oneT && return K(m) - Pi(m / n, m)
    n == zeroT && return K(m)
    m == zeroT || m == oneT && return T(Inf) #atanh(_sqrt(-1 + n)*tan(θ))/_sqrt(-1 + n)
    kc = _sqrt(oneT - m)
    nc = oneT - n
    return cel(kc, nc, oneT, oneT)
end

Π = Pi

"""
    complete_integrals(m, ns::NTuple{N}) -> (; K, E, Pi::NTuple{N})

The complete integrals `K(m)`, `E(m)` and `Π(n|m)` for each `n` in `ns`, from one shared Carlson duplication
([`DRFDJ`](@ref)). NaN where a value is not real (`m > 1`, `n > 1`); at `m = 1`, `K` is infinite and `E` is NaN.
"""
@inline function complete_integrals(m::T, ns::NTuple{N,T}) where {N,T}
    RF, RD, RJ = DRFDJ(zero(T), 1 - m, one(T), map(n -> 1 - n, ns))
    (; K = RF, E = RF - m * RD / 3, Pi = map((n, rj) -> RF + n * rj / 3, ns, RJ))
end

"""
    incomplete_integrals(φ, m, ns::NTuple{N}) -> (; F, E, Pi::NTuple{N})

The incomplete integrals `F(φ|m)`, `E(φ|m)` and `Π(n; φ|m)` for each `n` in `ns`, from one shared Carlson duplication
([`DRFDJ`](@ref)), for any real `φ` (its principal branch |φ| ≤ π/2 plus whole half-periods). NaN where a value is not
real (`m sin²φ > 1`, or `n sin²φ ≥ 1` on the principal branch); where `m sin²φ = 1` on it (`F` infinite), `E` is NaN.
"""
@inline function incomplete_integrals(φ::T, m::T, ns::NTuple{N,T}) where {N,T}
    nπ = round(φ / T(π))
    s, c = sincos(φ - nπ * T(π))
    s2 = s * s
    RF, RD, RJ = DRFDJ(c * c, 1 - m * s2, one(T), map(n -> 1 - n * s2, ns))
    F = s * RF
    E = s * (RF - m * s2 * RD / 3)
    Pi = map((n, rj) -> s * (RF + n * s2 * rj / 3), ns, RJ)
    iszero(nπ) && return (; F, E, Pi)
    complete = complete_integrals(m, ns)
    (; F = F + 2nπ * complete.K, E = E + 2nπ * complete.E, Pi = map((p, P) -> p + 2nπ * P, Pi, complete.Pi))
end

"""
    ellipj(u, m) -> (sn, cn, dn)

Jacobi elliptic functions `sn(u|m)`, `cn(u|m)`, `dn(u|m)` from a single amplitude evaluation.
Valid for all real `m` (negative `m`: imaginary-modulus transformation, A&S 16.10; `m > 1`:
reciprocal-modulus transformation, A&S 16.11).
"""
ellipj(u, m) = _ellipj(u, m, nothing)

"""
    ellipj(u, m, K) -> (sn, cn, dn)

`ellipj(u, m)` for `m ≤ 1` given `K = K(m)`, for callers that already hold it (e.g. a fixed modulus): the quarter-period
reduction for `m > 1/2` then needs no elliptic integral. `m > 1` gives NaN.
"""
function ellipj(u, m, K)
    s, c, d = _ellipj(u, m, K)
    bad = m > 1
    (ifelse(bad, oftype(s, NaN), s), ifelse(bad, oftype(c, NaN), c), ifelse(bad, oftype(d, NaN), d))
end

@inline function _ellipj(u::A, m::B, Kin) where {A,B}
    T = float(promote_type(A, B))
    u, m = T(u), T(m)
    # Both transformations are scalar selects around one inlined 0 ≤ m ≤ 1 core (one copy of the
    # AGM in GPU code). For m < 0 everything derives from the one rounded 1-μ = 1/(1-m), so the
    # transformation is exact for a single slightly perturbed m.
    neg = m < 0
    gt1 = m > 1
    # inverses taken of selected arguments: an unselected branch must stay finite (at m = 0, 1),
    # else reverse-mode AD multiplies its zero cotangent by Inf
    mcneg = inv(1 - ifelse(neg, m, zero(T)))
    k = _sqrt(ifelse(neg, mcneg, ifelse(gt1, m, one(T))))
    minv = inv(ifelse(gt1, m, one(T)))
    s, c, d = _ellipj01(
        ifelse(neg, u / k, k * u),
        ifelse(neg, -m * mcneg, ifelse(gt1, minv, m)),
        ifelse(neg, mcneg, ifelse(gt1, 1 - minv, 1 - m)),
        _core_K(Kin, neg, gt1, k),
    )
    invd = inv(d)
    # m > 1: sn(u|m) = sn(√m u|1/m)/√m, cn(u|m) = dn(√m u|1/m), dn(u|m) = cn(√m u|1/m)
    return (
        ifelse(neg, k * s * invd, s / k),
        ifelse(neg, c * invd, ifelse(gt1, d, c)),
        ifelse(neg, invd, ifelse(gt1, c, d)),
    )
end

# 0 ≤ m ≤ 1, mc = 1 - m (passed in so callers can supply it without rounding).
# m > 1/2: the amplitude has absolute error O(eps·u), so cn = cos(am) (and sn, dn near their small
# values) lose relative accuracy where am → π/2; near m = 1 that is the whole tail K/2 ≲ u ≲ 3K/2.
# There the complementary argument Δ = K - u is used (A&S 16.8):
#     sn(u) = cn(Δ)/dn(Δ),  cn(u) = √mc sn(Δ)/dn(Δ),  dn(u) = √mc/dn(Δ),
# and dn = √(cn² + mc sn²), free of the cancellation in √(1 - m sn²) near m = 1.
# The reductions u mod 4K, u - 2K, K - u are exact (fmod, Sterbenz) for the rounded K.
# K of the core's parameter from the caller's K(m): m < 0 → K(-m/(1-m)) = √(1-m)·K(m) = K(m)/k (A&S 17.4.17)
@inline _core_K(::Nothing, neg, gt1, k) = nothing
@inline _core_K(K, neg, gt1, k) = ifelse(neg, K / k, oftype(k, K))
_Kof(::Nothing, m) = K(m)
_Kof(Km, m) = Km

@inline function _ellipj01(u::T, m::T, mc::T, Kin = nothing) where {T}
    # m = 1: closed form keeps cn = dn = sech u relatively accurate where am → π/2
    iszero(mc) && (c = inv(cosh(u)); return (tanh(u), c, c))
    fold = mc < m
    x = u
    sgn_s = one(T)
    sgn_sc = one(T)
    comp = false
    if fold
        Km = _Kof(Kin, m)
        a = rem(abs(u), 4 * Km)                   # sn odd, cn/dn even in u
        sgn_s = copysign(one(T), u)
        if a >= 2 * Km                            # half-period shift: sn, cn → -sn, -cn
            a -= 2 * Km
            sgn_sc = -sgn_sc
        end
        if a > 3 * Km / 2                         # [3K/2, 2K) → (-K/2, 0]
            a -= 2 * Km
            sgn_sc = -sgn_sc
        end
        comp = abs(a) > Km / 2
        x = comp ? Km - a : a
    end
    s, c = sincos(_am(x, m))
    d = fold ? _sqrt(muladd(mc, s * s, c * c)) : _sqrt(muladd(-m, s * s, one(T)))
    if comp
        rt = _sqrt(mc)
        invd = inv(d)
        s, c, d = (c * invd, rt * s * invd, rt * invd)
    end
    return (sgn_s * sgn_sc * s, sgn_sc * c, d)
end

function _J(n, sinphi, m)
    oneT = one(typeof(sinphi))
    sinphi2 = sinphi ^ 2
    cosphi2 = oneT - sinphi2
    y = muladd(-m, sinphi2, oneT)
    p = muladd(-n, sinphi2, oneT)
    return sinphi * (sinphi2 / 3) * DRJ(cosphi2, y, oneT, p)[1]
end

function J(n::A, m::B) where {A,B}
    T = promote_type(A, B)
    n > one(T) && return m / n * J(m / n, m)
    kc = √(1 - m)
    nc = 1 - n
    return cel(kc, nc, zero(T), one(T))
end

function J(n::A, φ::B, m::C) where {A,B,C}
    T = promote_type(A, B, C)
    oneT = one(T)
    #Reduction of Amplitude
    φ == zero(T) && return zero(T)
    φ == T(π / 2) && return J(n, m)
    φ < zero(T) && return -J(n, -φ, m)

    if abs(φ) > T(π / 2) && m < oneT
        j = floor(φ / T(π))
        newφ = φ - j * T(π)
        signφ = sign(newφ)
        if abs(newφ) > T(π / 2)
            j += signφ * oneT
            newφ = newφ - signφ * T(π)
        end
        signφ = sign(newφ)

        return 2 * j * J(n, m) + signφ * J(n, abs(newφ), m)
    end

    # Reduction of parameter
    if zero(T) < φ < T(π / 2)
        sinφ, cosφ = sincos(φ)
        sinφ2 = sinφ^2
        m_sinφ2 = m * sinφ2
        if m_sinφ2 ≤ oneT
            nc = oneT - n
            iszero(m) && !iszero(n) && return (FukushimaT(sinφ / cosφ, nc) - φ) / n

            iszero(m) && iszero(n) && return φ / 2 - sin(2 * φ) / 4

            isone(m) && !isone(n) && return (atanh(sinφ) - FukushimaT(sinφ, -n)) / nc

            isone(m) && isone(n) && return (sinφ / (cosφ * cosφ) - atanh(sinφ)) / 2
        end
    end

    if oneT < m < inv(sin(φ)^2)
        φR = asin(√m * sin(φ))
        nR = n / m
        mR = inv(m)
        #return NaN
        return mR * √mR * J(nR, φR, mR)
    elseif m < zero(T)
        mc = oneT - m
        sinφ = sin(φ)
        sinφ2 = sinφ * sinφ
        φN = asin(sqrt(mc / muladd(-m, sinφ2, oneT)) * sinφ)
        nN = (n−m) / mc
        mN = -m / mc
        return mN * √mN * J(nN, φN, mN)
    end
    # Reduction of Characteristics
    if zero(T) < φ < oneT && zero(T) < m < oneT
        sinφ, cosφ = sincos(φ)
        sinφ2 = sinφ * sinφ
        sqrt_term = sqrt(muladd(-m, sinφ2, oneT))
        if n > one(T)
            # t = inv(x^2)
            # h = y - x
            nc = oneT - n
            t1 = sinφ / (cosφ * sqrt_term)
            h1 = nc * (n−m) / n
            n1 = m / n
            return (-F(φ, m) + FukushimaT(t1, h1) - n1 * J(n1, φ, m)) / n
        elseif n < zero(T)
            mc = oneT - m
            nc = oneT - n
            t2 = sinφ * cosφ / sqrt_term
            h2 = -n * (m - n) / nc
            n2 = (m−n) / nc
            #return NaN
            return (F(φ, m) - FukushimaT(t2, h2) - (mc / nc) * J(n2, φ, m)) / nc
        end
    end

    zero(T) < φ < T(π / 2) &&
        zero(T) < m < oneT &&
        zero(T) < n < oneT &&
        return _J(n, sin(φ), m)
    return T(NaN)
end

end # module
