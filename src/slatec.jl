#module SLATEC

export DRC, DRD, DRF, DRJ

#***BEGIN PROLOGUE  DRF
#***PURPOSE  Compute the incomplete or complete elliptic integral of the
#            1st kind.  For X, Y, and Z non-negative and at most one of
#            them zero, RF(X,Y,Z) = Integral from zero to infinity of
#                                -1/2     -1/2     -1/2
#                      (1/2)(t+X)    (t+Y)    (t+Z)    dt.
#            If X, Y or Z is zero, the integral is complete.
#***LIBRARY   SLATEC
#***CATEGORY  C14
#***TYPE      DOUBLE PRECISION (RF-S, DRF-D)
#***KEYWORDS  COMPLETE ELLIPTIC INTEGRAL, DUPLICATION THEOREM,
#             INCOMPLETE ELLIPTIC INTEGRAL, INTEGRAL OF THE FIRST KIND,
#             TAYLOR SERIES
#***AUTHOR  Carlson, B. C.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Notis, E. M.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Pexton, R. L.
#             Lawrence Livermore National Laboratory
#             Livermore, CA  94550

@inline function DRF(X::A, Y::B, Z::C) where {A,B,C}
    T = promote_type(A, B, C)

    ERRTOL = (4 * eps(T) / 2)^T(1 / 6)
    LOLIM = 5floatmin(T)
    UPLIM = floatmax(T) / 5
    oneT = one(T)
    inv3 = T(1 / 3)
    inv4 = T(1 / 4)
    C1 = T(1 / 24)
    C2 = T(3 / 44)
    C3 = T(1 / 14)
    C0 = T(1 / 10)

    ans = zero(T)
    min(X, Y, Z) < zero(T) && return (ans, 1)
    max(X, Y, Z) > UPLIM && return (ans, 3)
    min(X + Y, X + Z, Y + Z) < LOLIM && return (ans, 2)

    XN = X
    YN = Y
    ZN = Z
    MU = zero(T)
    XNDEV = zero(T)
    YNDEV = zero(T)
    ZNDEV = zero(T)

    while true
        MU = (XN + YN + ZN) * inv3
        ninvMU = -inv(MU)
        XNDEV = muladd(ninvMU, (MU + XN), 2)
        YNDEV = muladd(ninvMU, (MU + YN), 2)
        ZNDEV = muladd(ninvMU, (MU + ZN), 2)
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV))
        !(EPSLON >= ERRTOL) && break  # `!(≥)` rather than `<`: a NaN input terminates (→ NaN)
        XNROOT = _sqrt(XN)
        YNROOT = _sqrt(YN)
        ZNROOT = _sqrt(ZN)
        YNROOTZNROOT = YNROOT * ZNROOT
        LAMDA = muladd(XNROOT, (YNROOT + ZNROOT), YNROOTZNROOT)
        XN = (XN + LAMDA) * inv4
        YN = (YN + LAMDA) * inv4
        ZN = (ZN + LAMDA) * inv4
    end
    XNDEVYNDEV = XNDEV * YNDEV
    E2 = muladd(-ZNDEV, ZNDEV, XNDEVYNDEV)
    E3 = XNDEVYNDEV * ZNDEV
    S = oneT + muladd(E2, muladd(-C2, E3, muladd(C1, E2, -C0)), C3 * E3)
    ans = S / _sqrt(MU)

    return (ans, 0)
end

#***BEGIN PROLOGUE  DRD
#***PURPOSE  Compute the incomplete or complete elliptic integral of
#            the 2nd kind. For X and Y nonnegative, X+Y and Z positive,
#            DRD(X,Y,Z) = Integral from zero to infinity of
#                                -1/2     -1/2     -3/2
#                      (3/2)(t+X)    (t+Y)    (t+Z)    dt.
#            If X or Y is zero, the integral is complete.
#***LIBRARY   SLATEC
#***CATEGORY  C14
#***TYPE      DOUBLE PRECISION (RD-S, DRD-D)
#***KEYWORDS  COMPLETE ELLIPTIC INTEGRAL, DUPLICATION THEOREM,
#             INCOMPLETE ELLIPTIC INTEGRAL, INTEGRAL OF THE SECOND KIND,
#             TAYLOR SERIES
#***AUTHOR  Carlson, B. C.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Notis, E. M.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Pexton, R. L.
#             Lawrence Livermore National Laboratory
#             Livermore, CA  94550

@inline function DRD(X::A, Y::B, Z::C) where {A,B,C}
    T = promote_type(A, B, C)

    ERRTOL = (eps(T) / 6)^T(1 / 6)
    LOLIM = 2 / (floatmax(T))^T(2 / 3)
    TUPLIM = floatmin(T)^T(1 / 3)
    TUPLIM = (ERRTOL / 10)^T(1 / 3) / TUPLIM
    UPLIM = TUPLIM^2
    oneT = one(T)
    twoT = T(2)
    threeT = T(3)
    sixT = T(6)
    inv4 = T(1 / 4)
    inv5 = T(1 / 5)
    C1 = T(3 / 14)
    C2 = T(1 / 6)
    C3 = T(9 / 22)
    C4 = T(3 / 26)

    ans = zero(T)
    min(X, Y) < 0 && return (ans, 1)
    max(X, Y, Z) > UPLIM && return (ans, 3)
    min(X + Y, Z) < LOLIM && return (ans, 2)

    XN = X
    YN = Y
    ZN = Z
    SIGMA = zero(T)
    POWER4 = one(T)
    MU = zero(T)
    XNDEV = zero(T)
    YNDEV = zero(T)
    ZNDEV = zero(T)

    while true
        MU = (XN + YN + threeT * ZN) * inv5
        invMU = inv(MU)
        XNDEV = (MU - XN) * invMU
        YNDEV = (MU - YN) * invMU
        ZNDEV = (MU - ZN) * invMU
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV))
        !(EPSLON >= ERRTOL) && break  # NaN-terminating, as in DRF
        XNROOT = _sqrt(XN)
        YNROOT = _sqrt(YN)
        ZNROOT = _sqrt(ZN)
        ynrootznroot = YNROOT * ZNROOT
        LAMDA = muladd(XNROOT, YNROOT + ZNROOT, ynrootznroot)
        SIGMA = muladd(POWER4, inv(ZNROOT * (ZN + LAMDA)), SIGMA)
        POWER4 *= inv4
        XN = (XN + LAMDA) * inv4
        YN = (YN + LAMDA) * inv4
        ZN = (ZN + LAMDA) * inv4
    end

    EA = XNDEV * YNDEV
    EB = ZNDEV * ZNDEV
    EC = EA - EB
    ED = EA - sixT * EB
    EF = ED + EC + EC
    S1 = ED * (-C1 + C3 * ED * inv4 - threeT * C4 * ZNDEV * EF / twoT)
    S2 = ZNDEV * (C2 * EF + ZNDEV * (-C3 * EC + ZNDEV * C4 * EA))
    ans = threeT * SIGMA + POWER4 * (oneT + S1 + S2) / (MU * _sqrt(MU))

    return (ans, 0)
end

#***BEGIN PROLOGUE  DRC
#***PURPOSE  Calculate a double precision approximation to
#             DRC(X,Y) = Integral from zero to infinity of
#                              -1/2     -1
#                    (1/2)(t+X)    (t+Y)  dt,
#            where X is nonnegative and Y is positive.
#***LIBRARY   SLATEC
#***CATEGORY  C14
#***TYPE      DOUBLE PRECISION (RC-S, DRC-D)
#***KEYWORDS  DUPLICATION THEOREM, ELEMENTARY FUNCTIONS,
#             ELLIPTIC INTEGRAL, TAYLOR SERIES
#***AUTHOR  Carlson, B. C.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Notis, E. M.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Pexton, R. L.
#             Lawrence Livermore National Laboratory
#             Livermore, CA  94550

@inline function DRC(X::A, Y::B) where {A,B}
    T = promote_type(A, B)

    ERRTOL = (eps(T) / 32)^T(1 / 6)
    LOLIM = T(5) * floatmin(T)
    UPLIM = T(floatmax(T) / 5)
    oneT = one(T)
    twoT = T(2)
    inv3 = T(1 / 3)
    inv4 = T(1 / 4)
    C1 = T(1 / 7)
    C2 = T(9 / 22)
    C3 = T(3 / 8)
    C4 = T(3 / 10)

    ans = zero(T)

    (X < zero(T) || Y <= zero(T)) && return (ans, 1)
    max(X, Y) > UPLIM && return (ans, 3)
    X + Y < LOLIM && return (ans, 2)

    XN = X
    YN = Y
    MU = zero(T)
    SN = zero(T)

    while true
        MU = (XN + YN + YN) * inv3
        invMU = inv(MU)
        SN = muladd(invMU, YN + MU, -twoT)
        !(abs(SN) >= ERRTOL) && break  # NaN-terminating, as in DRF
        LAMDA = muladd(twoT * _sqrt(XN), _sqrt(YN), YN)
        XN = (XN + LAMDA) * inv4
        YN = (YN + LAMDA) * inv4
    end

    S = SN^2 * muladd(SN, muladd(SN, muladd(SN, C2, C3), C1), C4)
    ans = (oneT + S) / _sqrt(MU)

    return (ans, 0)
end

#***BEGIN PROLOGUE  DRJ
#***PURPOSE  Compute the incomplete or complete (X or Y or Z is zero)
#            elliptic integral of the 3rd kind.  For X, Y, and Z non-
#            negative, at most one of them zero, and P positive,
#             RJ(X,Y,Z,P) = Integral from zero to infinity of
#                              -1/2     -1/2     -1/2     -1
#                    (3/2)(t+X)    (t+Y)    (t+Z)    (t+P)  dt.
#***LIBRARY   SLATEC
#***CATEGORY  C14
#***TYPE      DOUBLE PRECISION (RJ-S, DRJ-D)
#***KEYWORDS  COMPLETE ELLIPTIC INTEGRAL, DUPLICATION THEOREM,
#             INCOMPLETE ELLIPTIC INTEGRAL, INTEGRAL OF THE THIRD KIND,
#             TAYLOR SERIES
#***AUTHOR  Carlson, B. C.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Notis, E. M.
#             Ames Laboratory-DOE
#             Iowa State University
#             Ames, IA  50011
#           Pexton, R. L.
#             Lawrence Livermore National Laboratory
#             Livermore, CA  94550

function DRJ(X::A, Y::B, Z::C, P::D) where {A,B,C,D}
    T = promote_type(A, B, C, D)

    ERRTOL = (eps(T) / 6)^T(1 / 6)
    LOLIM = (5floatmin(T))^T(1 / 3)
    UPLIM = T(3 / 10) * (floatmax(T) / 5)^T(1 / 3)
    twoT = T(2)
    inv4 = T(1 / 4)
    inv5 = T(1 / 5)

    C1 = T(3 / 14)
    C2 = T(1 / 3)
    C3 = T(3 / 22)
    C4 = T(3 / 26)

    ans = zero(T)

    min(X, Y, Z) < zero(T) && return (ans, 1)
    max(X, Y, Z, P) > UPLIM && return (ans, 3)
    min(X + Y, X + Z, Y + Z, P) < LOLIM && return (ans, 2)

    IER = 0
    XN = X
    YN = Y
    ZN = Z
    PN = P
    SIGMA = zero(T)
    POWER4 = one(T)
    MU = zero(T)
    XNDEV = zero(T)
    YNDEV = zero(T)
    ZNDEV = zero(T)
    PNDEV = zero(T)

    while true
        XNYNZN = XN + YN + ZN
        MU = (XNYNZN + twoT * PN) * inv5
        invMU = inv(MU)
        XNDEV = (MU - XN) * invMU
        YNDEV = (MU - YN) * invMU
        ZNDEV = (MU - ZN) * invMU
        PNDEV = (MU - PN) * invMU
        EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV), abs(PNDEV))
        !(EPSLON >= ERRTOL) && break  # NaN-terminating, as in DRF
        XNROOT = _sqrt(XN)
        YNROOT = _sqrt(YN)
        ZNROOT = _sqrt(ZN)
        YNROOTZNROOT = YNROOT * ZNROOT
        rootsum = XNROOT + YNROOT + ZNROOT
        LAMDA = muladd(XNROOT, (YNROOT + ZNROOT), YNROOTZNROOT)
        pn_plus_lamda = PN + LAMDA
        alpha_base = muladd(PN, rootsum, XNROOT * YNROOTZNROOT)
        ALFA = alpha_base * alpha_base
        BETA = PN * pn_plus_lamda * pn_plus_lamda
        drc, IER = DRC(ALFA, BETA)
        SIGMA = muladd(POWER4, drc, SIGMA)
        POWER4 *= inv4
        XN = (XN + LAMDA) * inv4
        YN = (YN + LAMDA) * inv4
        ZN = (ZN + LAMDA) * inv4
        PN = pn_plus_lamda * inv4
    end
    YNDEVZNDEV = YNDEV * ZNDEV
    EA = muladd(XNDEV, (YNDEV + ZNDEV), YNDEVZNDEV)
    EB = XNDEV * YNDEVZNDEV
    EC = PNDEV * PNDEV
    E2 = EA - 3 * EC
    E3 = EB + 2 * PNDEV * (EA - EC)
    S1 = 1 + E2 * (-C1 + 3C3 / 4 * E2 - 3C4 / 2 * E3)
    S2 = EB * (C2 / 2 + PNDEV * (-C3 - C3 + PNDEV * C4))
    S3 = PNDEV * EA * (C2 - PNDEV * C3) - C2 * PNDEV * EC
    ans = 3SIGMA + POWER4 * (S1 + S2 + S3) / (MU * _sqrt(MU))

    return (ans, IER)
end

@inline function DRFJ(X::A, Y::B, Z::C, P::D) where {A,B,C,D}
    T = promote_type(A, B, C, D)

    ERRTOLJ = (eps(T) / 6)^T(1 / 6)
    LOLIMJ = (5floatmin(T))^T(1 / 3)
    UPLIMJ = T(3 / 10) * (floatmax(T) / 5)^T(1 / 3)

    ERRTOL = (4 * eps(T) / 2)^T(1 / 6)
    LOLIM = 5floatmin(T)
    UPLIM = floatmax(T) / 5
    oneT = one(T)
    twoT = T(2)
    inv3 = T(1 / 3)
    inv4 = T(1 / 4)
    inv5 = T(1 / 5)
    c0 = T(1 / 10)

    ans = zero(T)
    ansJ = zero(T)

    ierr1 = 0
    ierr2 = 0
    min(X, Y, Z) < zero(T) && return (ans, 1, ansJ, 1)
    ierr1 = max(X, Y, Z) > UPLIM ? 3 : 0
    ierr2 = max(X, Y, Z, P) > UPLIMJ ? 3 : 0
    if ierr1 != 0 || ierr2 != 0
        return (ans, ierr1, ansJ, ierr2)
    end
    ierr1 = min(X + Y, X + Z, Y + Z) < LOLIM ? 2 : 0
    ierr2 = min(X + Y, X + Z, Y + Z, P) < LOLIMJ ? 2 : 0
    if ierr1 != 0 || ierr2 != 0
        return (ans, ierr1, ansJ, ierr2)
    end


    C1 = T(1 / 24)
    C2 = T(3 / 44)
    C3 = T(1 / 14)

    C1J = T(3 / 14)
    C2J = T(1 / 3)
    C3J = T(3 / 22)
    C4J = T(3 / 26)


    XN = X
    YN = Y
    ZN = Z
    PN = P
    MU = zero(T)
    XNDEV = zero(T)
    YNDEV = zero(T)
    ZNDEV = zero(T)

    IER = 0
    SIGMA = zero(T)
    POWER4 = one(T)
    MUJ = zero(T)
    XNDEVJ = zero(T)
    YNDEVJ = zero(T)
    ZNDEVJ = zero(T)
    PNDEVJ = zero(T)

    fflag = true
    jflag = true
    while true
        XNYNZN = XN + YN + ZN
        if fflag
            MU = XNYNZN * inv3
            ninvMU = -inv(MU)
            XNDEV = muladd(ninvMU, (MU + XN), 2)
            YNDEV = muladd(ninvMU, (MU + YN), 2)
            ZNDEV = muladd(ninvMU, (MU + ZN), 2)
            EPSLON = max(abs(XNDEV), abs(YNDEV), abs(ZNDEV))
            fflag = EPSLON ≥ ERRTOL
        end

        if jflag
            MUJ = (XNYNZN + twoT * PN) * inv5
            invMUJ = inv(MUJ)
            XNDEVJ = (MUJ - XN) * invMUJ
            YNDEVJ = (MUJ - YN) * invMUJ
            ZNDEVJ = (MUJ - ZN) * invMUJ
            PNDEVJ = (MUJ - PN) * invMUJ
            EPSLONJ = max(abs(XNDEVJ), abs(YNDEVJ), abs(ZNDEVJ), abs(PNDEVJ))
            jflag = EPSLONJ ≥ ERRTOLJ
        end
        fflag || jflag || break

        XNROOT = _sqrt(XN)
        YNROOT = _sqrt(YN)
        ZNROOT = _sqrt(ZN)
        YNROOTZNROOT = YNROOT * ZNROOT
        rootsum = XNROOT + YNROOT + ZNROOT
        LAMDA = muladd(XNROOT, (YNROOT + ZNROOT), YNROOTZNROOT)
        pn_plus_lamda = PN + LAMDA
        ALFA = muladd(PN, rootsum, XNROOT * YNROOTZNROOT)^2
        BETA = PN * pn_plus_lamda^2
        drc, IER = DRC(ALFA, BETA)
        SIGMA = muladd(POWER4, drc, SIGMA)
        POWER4 *= inv4

        XN = (XN + LAMDA) * inv4
        YN = (YN + LAMDA) * inv4
        ZN = (ZN + LAMDA) * inv4
        PN = pn_plus_lamda * inv4
    end
    XNDEVYNDEV = XNDEV * YNDEV
    E2 = muladd(-ZNDEV, ZNDEV, XNDEVYNDEV)
    E3 = XNDEVYNDEV * ZNDEV
    S = oneT + muladd(E2, muladd(-C2, E3, muladd(C1, E2, -c0)), C3 * E3)
    ans = S / _sqrt(MU)

    YNDEVZNDEVJ = YNDEVJ * ZNDEVJ
    EAJ = muladd(XNDEVJ, (YNDEVJ + ZNDEVJ), YNDEVZNDEVJ)
    EBJ = XNDEVJ * YNDEVZNDEVJ
    ECJ = PNDEVJ * PNDEVJ
    E2J = EAJ - 3 * ECJ
    E3J = muladd(twoT * PNDEVJ, EAJ - ECJ, EBJ)
    S1J = oneT + E2J * (-C1J + 3C3J / 4 * E2J - 3C4J / 2 * E3J)
    S2J = EBJ * (C2J / twoT + PNDEVJ * (-C3J - C3J + PNDEVJ * C4J))
    S3J = PNDEVJ * EAJ * (C2J - PNDEVJ * C3J) - C2J * PNDEVJ * ECJ
    ansJ = 3SIGMA + POWER4 * (S1J + S2J + S3J) / (MUJ * _sqrt(MUJ))


    return (ans, 0, ansJ, IER)
end

"""
    DRFDJ(X, Y, Z, Ps::NTuple{N}) -> (RF, RD, NTuple{N} of RJ)

`RF(X, Y, Z)`, `RD(X, Y, Z)` and `RJ(X, Y, Z, P)` for several `P`, from one shared duplication of `(X, Y, Z)` iterated
until all of them have converged (the tolerances and series of `DRF`, `DRD`, `DRJ`). No error codes: with two of
`X, Y, Z` zero the integrals are infinite; other arguments outside the domain give NaN for the integrals they enter,
without holding up the others. Unrolled over `N`, allocation-free, GPU-compatible; inlined, an output the caller drops
costs only its part in the convergence test.
"""
@inline function DRFDJ(X::T, Y::T, Z::T, Ps::NTuple{N,T}) where {N,T}
    # divergent; the duplication would not converge
    count(iszero, (X, Y, Z)) ≥ 2 && return (T(Inf), T(Inf), map(P -> P > zero(T) ? T(Inf) : T(NaN), Ps))
    state = (; XN = X, YN = Y, ZN = Z, PN = Ps, SIGMAD = zero(T), SIGMAJ = map(zero, Ps), POWER4 = one(T))
    dev = _drfdj_deviations(state)
    while _drfdj_unconverged(dev)
        state = _drfdj_step(state)
        dev = _drfdj_deviations(state)
    end
    (; SIGMAD, SIGMAJ, POWER4) = state
    RJ = map(dev.J, SIGMAJ, Ps) do d, S, P
        P > zero(T) ? 3S + POWER4 * _rj_series(d) : T(NaN)   # DRC returns 0 for P ≤ 0
    end
    (_rf_series(dev.F), 3SIGMAD + POWER4 * _rj_series(dev.D), RJ)
end

# means and relative deviations of the RF (X, Y, Z), RD (X, Y, Z, Z) and RJ (X, Y, Z, P) arguments
@inline function _drfdj_deviations((; XN, YN, ZN, PN))
    T = typeof(XN)
    (; F = _deviations((XN + YN + ZN) * T(1 / 3), (XN, YN, ZN)),
       D = _deviations((XN + YN + 3ZN) * T(1 / 5), (XN, YN, ZN, ZN)),
       J = map(P -> _deviations((XN + YN + ZN + 2P) * T(1 / 5), (XN, YN, ZN, P)), PN))
end
@inline function _deviations(MU, args)
    invMU = inv(MU)
    (; MU, DEV = map(v -> (MU - v) * invMU, args))
end

# tolerances of DRF and DRD/DRJ; `≥` is false for NaN, so a NaN integral counts as converged
@inline function _drfdj_unconverged((; F, D, J))
    T = typeof(F.MU)
    tol = (eps(T) / 6)^T(1 / 6)
    maximum(abs, F.DEV) ≥ (2eps(T))^T(1 / 6) || maximum(abs, D.DEV) ≥ tol || any(map(d -> maximum(abs, d.DEV) ≥ tol, J))
end

# one duplication step, (X, Y, Z, P) → (· + λ)/4, adding this step's terms to the RD and RJ sums
@inline function _drfdj_step((; XN, YN, ZN, PN, SIGMAD, SIGMAJ, POWER4))
    XNROOT, YNROOT, ZNROOT = _sqrt(XN), _sqrt(YN), _sqrt(ZN)
    LAMDA = muladd(XNROOT, YNROOT + ZNROOT, YNROOT * ZNROOT)
    SIGMAJ = map(PN, SIGMAJ) do P, S
        ALFA = muladd(P, XNROOT + YNROOT + ZNROOT, XNROOT * YNROOT * ZNROOT)^2
        muladd(POWER4, first(DRC(ALFA, P * (P + LAMDA)^2)), S)
    end
    (; XN = (XN + LAMDA) / 4, YN = (YN + LAMDA) / 4, ZN = (ZN + LAMDA) / 4, PN = map(P -> (P + LAMDA) / 4, PN),
       SIGMAD = muladd(POWER4, inv(ZNROOT * (ZN + LAMDA)), SIGMAD), SIGMAJ, POWER4 = POWER4 / 4)
end

# truncated series of RF, and of RD/RJ without their sums and 4⁻ⁿ factor, in the final deviations
@inline function _rf_series((; MU, DEV))
    T = typeof(MU)
    XNDEV, YNDEV, ZNDEV = DEV
    E2 = muladd(-ZNDEV, ZNDEV, XNDEV * YNDEV)
    E3 = XNDEV * YNDEV * ZNDEV
    (1 + muladd(E2, muladd(-T(3 / 44), E3, muladd(T(1 / 24), E2, -T(1 / 10))), T(1 / 14) * E3)) / _sqrt(MU)
end
@inline function _rj_series((; MU, DEV))
    T = typeof(MU)
    XNDEV, YNDEV, ZNDEV, PNDEV = DEV
    EA = muladd(XNDEV, YNDEV + ZNDEV, YNDEV * ZNDEV)
    EB = XNDEV * YNDEV * ZNDEV
    EC = PNDEV * PNDEV
    E2 = EA - 3EC
    E3 = muladd(2PNDEV, EA - EC, EB)
    S1 = 1 + E2 * (-T(3 / 14) + T(9 / 88) * E2 - T(9 / 52) * E3)
    S2 = EB * (T(1 / 6) + PNDEV * (-T(3 / 11) + PNDEV * T(3 / 26)))
    S3 = PNDEV * (EA * (T(1 / 3) - PNDEV * T(3 / 22)) - T(1 / 3) * EC)
    (S1 + S2 + S3) / (MU * _sqrt(MU))
end

#end # module
