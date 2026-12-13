_lrfep_sr(r, rc) = iszero(r) ? Inf : _erfc64(r / rc) / r
function _lrfep_lr(r, rc)
    scaled = r / rc
    scaled < 1e-5 && return ((2 / sqrt(pi)) / rc) * (1 - scaled^2 / 3)
    return _erf_real(scaled) / r
end

"""Short-range Coulomb kernel `erfc(r/r_c)/r`, singular at zero."""
function v_coulomb_sr(r::Real, r_c::Real)
    r >= 0 || throw(ArgumentError("r must be nonnegative"))
    return _lrfep_sr(Float64(r), _lrfep_positive(r_c, "r_c"))
end

"""Long-range Coulomb kernel `erf(r/r_c)/r` with its continuous zero-distance value."""
function v_coulomb_lr(r::Real, r_c::Real)
    r >= 0 || throw(ArgumentError("r must be nonnegative"))
    return _lrfep_lr(Float64(r), _lrfep_positive(r_c, "r_c"))
end

function _lrfep_bridge_charge(atoms, n)
    n == 0 && return 0.0
    return Float64(n) * (n - 1) / 2 + n * sum(at -> abs(effective_Z(at)), atoms; init=0.0)
end

# The screened tail difference is bounded by |Z_eff|/r for either screen.
# Gaussian terms are bounded separately, including zero-charge local ECPs.
function _lrfep_bridge_gaussians(atoms, n)
    bounded, slope = 0.0, 0.0
    n == 0 && return bounded, slope
    for at in atoms
        ecp = at.ecp
        ecp === nothing && continue
        for (a, gamma, power) in zip(ecp.gauss_A, ecp.gauss_gamma, ecp.gauss_powers)
            iszero(a) && continue
            if power == 0
                bounded += abs(a)
            elseif gamma > 0
                bounded += abs(a) * (inv(sqrt(2exp(1.0))) / sqrt(gamma))
            else
                slope += abs(a)
            end
        end
    end
    return n * bounded, n * slope
end

function _lrfep_bridge_inputs(X, Y, mol, dt, kappa, r_c)
    x = _lrfep_check_coordinates(_lrfep_coordinates(X))
    y = _lrfep_check_coordinates(_lrfep_coordinates(Y))
    size(x) == size(y) || throw(DimensionMismatch("bridge endpoints must have the same shape"))
    atoms = _lrfep_scalar_atoms(mol)
    n = size(x, 2)
    charge = _lrfep_bridge_charge(atoms, n)
    bounded, slope = _lrfep_bridge_gaussians(atoms, n)
    all(isfinite, (charge, bounded, slope)) ||
        throw(ArgumentError("short-range bridge potential bounds must be finite"))
    return x, y, atoms, _lrfep_positive(dt, "dt"), _lrfep_positive(kappa, "kappa"),
        _lrfep_positive(r_c, "r_c"), charge, bounded, slope
end

@inline function _lrfep_ecp_sr_screen(ecp, r, rc)
    u = r / rc
    z = ecp.Z_val
    return if ecp.screen_type === :erf
        a = ecp.alpha_loc * r
        if iszero(r)
            (2z / sqrt(pi)) * (inv(rc) - ecp.alpha_loc)
        elseif min(u, a) >= 1
            z * (_erfc64(a) - _erfc64(u)) / r
        else
            z * (_erf_real(u) - _erf_real(a)) / r
        end
    else
        a = (sqrt(ecp.alpha_loc) * r)^2
        if iszero(r)
            2z / (sqrt(pi) * rc)
        elseif u >= 1
            z * (exp(-a) - _erfc64(u)) / r
        else
            z * (_erf_real(u) + expm1(-a)) / r
        end
    end
end

@inline function _lrfep_ecp_sr(ecp, r, rc)
    value = _lrfep_ecp_sr_screen(ecp, r, rc)
    for (a, gamma, power) in zip(ecp.gauss_A, ecp.gauss_gamma, ecp.gauss_powers)
        gaussian = iszero(gamma) ? 1.0 : exp(-(sqrt(gamma) * r)^2)
        value += a * gaussian * (power == 0 ? 1.0 : r)
    end
    return value
end

@inline function _lrfep_ecp_sr_gaussian_mean(ecp, r, sigma2, rc)
    iszero(sigma2) && return _lrfep_ecp_sr(ecp, r, rc)
    long = hypot(rc, sqrt(2sigma2))
    return _eval_local_ecp_gaussian_conv(ecp, r, sigma2) + ecp.Z_val * _lrfep_lr(r, long)
end

function _lrfep_bridge_erf(x::BigFloat)
    value = BigFloat()
    ccall((:mpfr_erf, Base.MPFR.libmpfr), Cint,
        (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
        value, x, Base.MPFR.MPFRRoundNearest)
    return value
end

_lrfep_bridge_erf(x::Float64) = _erf_real(x)
_lrfep_bridge_erfc(x::Float64) = _erfc64(x)
function _lrfep_bridge_erfc(x::BigFloat)
    value = BigFloat()
    ccall((:mpfr_erfc, Base.MPFR.libmpfr), Cint,
        (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
        value, x, Base.MPFR.MPFRRoundNearest)
    return value
end

_lrfep_bridge_erf_over_r(r, width) =
    iszero(r) ? 2 / (sqrt(oftype(width, pi)) * width) : _lrfep_bridge_erf(r / width) / r

function _lrfep_ecp_sr_gaussian_mean(ecp, r::BigFloat, sigma2::BigFloat, rc::BigFloat)
    alpha = BigFloat(ecp.alpha_loc)
    short = sqrt(2sigma2)
    long = hypot(rc, short)
    value = zero(r)
    if !iszero(ecp.Z_val)
        screened = if ecp.screen_type === :erf
            _lrfep_bridge_erf_over_r(r, hypot(inv(alpha), short))
        else
            c = 1 + alpha * short^2
            _lrfep_bridge_erf_over_r(r, short) -
                exp(-alpha * r^2 / c) * _lrfep_bridge_erf_over_r(r, short * sqrt(c)) / sqrt(c)
        end
        value = ecp.Z_val * (_lrfep_bridge_erf_over_r(r, long) - screened)
    end
    for (a, gamma, power) in zip(ecp.gauss_A, ecp.gauss_gamma, ecp.gauss_powers)
        iszero(a) && continue
        c = 1 + gamma * short^2
        term = a * exp(-gamma * r^2 / c) / (c * sqrt(c))
        if power == 1
            width = short / sqrt(c)
            radius = r / c
            y = radius / width
            central = width * exp(-y^2) / sqrt(BigFloat(pi))
            term *= iszero(radius) ? 2central :
                central + (radius + width^2 / (2radius)) * _lrfep_bridge_erf(y)
        end
        value += term
    end
    return value
end

@inline function _lrfep_sr_gaussian_mean(r, sigma2, rc)
    short = sqrt(2 * sigma2)
    long = hypot(rc, short)
    if iszero(r)
        return (2 / sqrt(oftype(long, pi))) * (rc / long)^2 / (short * (1 + short / long))
    elseif r < short
        return (_lrfep_bridge_erf(r / short) - _lrfep_bridge_erf(r / long)) / r
    end
    return (_lrfep_bridge_erfc(r / long) - _lrfep_bridge_erfc(r / short)) / r
end

function _lrfep_sr_potential(X, atoms, sr_pair, sr_nucleus, sr_ecp)
    potential = 0.0
    for i in axes(X, 2)
        for j in 1:(i - 1)
            r = hypot(X[1, i] - X[1, j], X[2, i] - X[2, j], X[3, i] - X[3, j])
            potential += sr_pair(r)
        end
        for at in atoms
            r = hypot(X[1, i] - at.center[1], X[2, i] - at.center[2], X[3, i] - at.center[3])
            if at.ecp !== nothing
                potential += sr_ecp(at.ecp, r)
            elseif !iszero(effective_Z(at))
                potential -= effective_Z(at) * sr_nucleus(r)
            end
        end
    end
    return potential
end
