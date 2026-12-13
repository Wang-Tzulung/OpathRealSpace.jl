@inline _lrfep_logabs(x) = iszero(x) ? -Inf : log(abs(float(x)))
@inline _lrfep_signed_exp(log_magnitude, negative) =
    negative ? -exp(log_magnitude) : exp(log_magnitude)

@inline _lrfep_fragment_action_gap(a, b) = float(a - b)
@inline _lrfep_fragment_action_gap(a::AbstractFloat, b::AbstractFloat) = a - b

@inline function _lrfep_fragment_action_gap(a::T, b::T) where {T<:Union{Int8,Int16,Int32,Int64}}
    return float(widen(a) - widen(b))
end

function _lrfep_fragment_action_gap(a::Union{AbstractFloat,Integer,Rational},
        b::Union{AbstractFloat,Integer,Rational})
    # Mixed inputs also need an exact subtraction before float promotion.
    gap = _lrfep_fragment_exact(a) - _lrfep_fragment_exact(b)
    return convert(promote_type(typeof(float(a)), typeof(float(b))), gap)
end

function _lrfep_scaled_fragment_moments(x, dx, action, d_action)
    # Center the actions before combining them with coefficient magnitudes.
    # Zero paths cannot set the action origin for either group.
    origin = nothing
    for (a, da, v) in zip(x, dx, action)
        iszero(a) && iszero(da) && continue
        if isnothing(origin) || v < origin
            origin = v
        end
    end
    if isnothing(origin)
        value = map(a -> zero(float(a)), x)
        return (value=value, rate=copy(value), origin=0.0, shift=0, lost_value=false)
    end
    # Keep coefficient significands out of logarithms. Equal actions cancel
    # exactly from the weighting, leaving only a shared binary scale.
    terms = map(zip(x, dx, action, d_action)) do (a, da, v, dv)
        am, ae = frexp(float(a))
        dm, de = frexp(float(da))
        vm, ve = frexp(float(dv))
        active = !(iszero(a) && iszero(da))
        q = active ? exp(-_lrfep_fragment_action_gap(v, origin)) : one(float(origin))
        qm, qe = frexp(q)
        return (am * qm, ae + qe, dm * qm, de + qe, am * vm * qm, ae + ve + qe,
            active && q < floatmin(typeof(q)))
    end
    shift = maximum((power for (am, ae, dm, de, vm, ve, _) in terms
        for (m, power) in ((am, ae), (dm, de), (vm, ve)) if !iszero(m)); init=typemin(Int))
    shift == typemin(Int) && (shift = 0)
    value = [ldexp(am, ae - shift) for (am, ae, _, _, _, _, _) in terms]
    rate = similar(value, promote_type(eltype(value), typeof(first(terms)[3]), typeof(first(terms)[5])))
    lost_value = false
    for (i, (am, _, dm, de, vm, ve, lost_q)) in enumerate(terms)
        explicit_rate = ldexp(dm, de - shift)
        action_rate = ldexp(vm, ve - shift)
        rate[i] = explicit_rate - action_rate
        lost_value |= lost_q || _lrfep_lost_fragment_term(am, value[i]) ||
            _lrfep_lost_fragment_term(dm, explicit_rate) || _lrfep_lost_fragment_term(vm, action_rate) ||
            _lrfep_fragment_cancellation(rate[i], abs(explicit_rate) + abs(action_rate))
    end
    return (value=value, rate=rate, origin=origin, shift=shift, lost_value=lost_value)
end

@inline _lrfep_lost_fragment_term(coefficient, term) =
    !iszero(coefficient) && abs(term) < floatmin(typeof(term))
@inline _lrfep_fragment_cancellation(value, magnitude) =
    magnitude > 0 && abs(value) <= 1e-8 * magnitude

@inline function _lrfep_rescale_signed(value, log_scale, scale)
    iszero(value) && return value
    if isfinite(scale) && scale >= floatmin(typeof(scale))
        return value * scale
    end
    return _lrfep_signed_exp(log(abs(value)) + log_scale, signbit(value))
end

function _lrfep_fragment_wide_sum(values)
    total = zero(eltype(values))
    correction = total
    for value in values
        updated = total + value
        # Retain a small term even when larger terms cancel later.
        correction += abs(total) >= abs(value) ? (total - updated) + value : (value - updated) + total
        total = updated
    end
    return total + correction
end

function _lrfep_fragment_force_moments(numerator, denominator, n)
    a, da = numerator.value, numerator.rate
    w, dw = denominator.value, denominator.rate
    denom = mean(w)
    isfinite(denom) && !iszero(denom) || return nothing
    # Subtract the ratio and derivative of a reference path. When one path
    # dominates, its influence comes from the small corrections to those
    # references, even if the reported F and dF round to the reference values.
    _, ref_index = findmax(abs, w)
    ref = w[ref_index]
    ref_ratio = a[ref_index] / ref
    ref_rate = (da[ref_index] - ref_ratio * dw[ref_index]) / ref
    centered_a = a .- ref_ratio .* w
    centered_da = da .- ref_ratio .* dw .- ref_rate .* w
    centered_a[ref_index] = centered_da[ref_index] = 0
    avg_a, avg_dw = mean(a), mean(dw)
    avg_centered_a, avg_centered_da = mean(centered_a), mean(centered_da)
    F_correction = avg_centered_a / denom
    rate_ratio = avg_dw / denom
    centered_rate, ratio_rate = avg_centered_da / denom, F_correction * rate_ratio
    dF_correction = centered_rate - ratio_rate
    F = avg_a / denom
    dF = ref_rate + dF_correction
    if _lrfep_fragment_cancellation(denom, mean(abs, w)) ||
        _lrfep_fragment_cancellation(avg_a, mean(abs, a)) ||
        _lrfep_fragment_cancellation(avg_dw, mean(abs, dw)) ||
        _lrfep_fragment_cancellation(avg_centered_a, mean(abs, centered_a)) ||
        _lrfep_fragment_cancellation(avg_centered_da, mean(abs, centered_da)) ||
        _lrfep_fragment_cancellation(dF_correction, abs(centered_rate) + abs(ratio_rate)) ||
        _lrfep_fragment_cancellation(dF, abs(ref_rate) + abs(dF_correction))
        return nothing
    end
    influence = ((centered_da .- F_correction .* dw .- dF_correction .* w) .-
        rate_ratio .* (centered_a .- F_correction .* w)) ./ denom
    origin_delta = _lrfep_fragment_action_gap(denominator.origin, numerator.origin)
    shift = numerator.shift - denominator.shift
    log_scale = origin_delta + shift * log(oftype(origin_delta, 2))
    scale = exp(log_scale)
    rescale(x) = iszero(origin_delta) ? ldexp(x, shift) : _lrfep_rescale_signed(x, log_scale, scale)
    return _lrfep_fragment_statistics(dF, F, influence, rescale, n)
end

function _lrfep_fragment_statistics(dF, F, influence, rescale, n)
    isfinite(F) && isfinite(dF) && all(isfinite, influence) || return nothing
    # Normalize before squaring so a representable standard error can survive
    # even when the corresponding variance lies outside the floating-point range.
    influence_scale = maximum(abs, influence)
    sigma_scaled = iszero(influence_scale) ? influence_scale :
        influence_scale * sqrt(var(influence ./ influence_scale))
    sigma = rescale(sigma_scaled)
    return (dF=rescale(dF), F=rescale(F), influence=rescale.(influence),
        variance=sigma^2, se=rescale(sigma_scaled / sqrt(n)))
end

_lrfep_fragment_exact(x::Union{AbstractFloat,Integer,Rational}) = Rational{BigInt}(x)
_lrfep_fragment_exact(x) = Rational{BigInt}(BigFloat(x))

function _lrfep_fragment_wide_fallback(a0, da0, w0, dw0, v_int, dv_int, n)
    actions = _lrfep_fragment_exact.(v_int)
    paths = map(zip(a0, da0, w0, dw0, dv_int)) do (a, da, w, dw, dv)
        a, da, w, dw, dv = _lrfep_fragment_exact.((a, da, w, dw, dv))
        return (a, da - a * dv, w, dw - w * dv)
    end
    # Cancel coefficients before rounding any Boltzmann weight. The grouped
    # moments and the individual path influences use the same weights.
    groups = Dict{Rational{BigInt},NTuple{4,Rational{BigInt}}}()
    zero_group = ntuple(_ -> zero(Rational{BigInt}), 4)
    for (action, path) in zip(actions, paths)
        all(iszero, path) && continue
        group = get(groups, action, zero_group)
        groups[action] = group .+ path
    end
    all(group -> iszero(group[3]), values(groups)) &&
        throw(DomainError(0.0, "the mean weighted denominator must be finite and nonzero"))

    origin = minimum(keys(groups))
    weights = Dict(action => exp(BigFloat(origin - action)) for action in keys(groups))
    q = [get(weights, action, zero(BigFloat)) for action in actions]
    weighted_sum(coefficient) = _lrfep_fragment_wide_sum(
        [BigFloat(coefficient(path)) * weights[action] for (action, path) in groups])
    sum_w = weighted_sum(path -> path[3])
    isfinite(sum_w) && !iszero(sum_w) || return nothing

    _, ref_index = findmax([abs(BigFloat(path[3]) * qi) for (path, qi) in zip(paths, q)])
    a, da, w, dw = paths[ref_index]
    ref_ratio = a / w
    ref_rate = (da - ref_ratio * dw) / w
    centered_a(path) = path[1] - ref_ratio * path[3]
    centered_da(path) = path[2] - ref_ratio * path[4] - ref_rate * path[3]
    F = weighted_sum(first) / sum_w
    F_correction = weighted_sum(centered_a) / sum_w
    rate_ratio = weighted_sum(last) / sum_w
    dF_correction = weighted_sum(centered_da) / sum_w - F_correction * rate_ratio
    dF = BigFloat(ref_rate) + dF_correction
    denom = sum_w / n
    influence = map(zip(paths, q)) do (path, qi)
        w, dw = BigFloat(path[3]), BigFloat(path[4])
        residual = BigFloat(centered_da(path)) - F_correction * dw - dF_correction * w -
            rate_ratio * (BigFloat(centered_a(path)) - F_correction * w)
        return (residual * qi) / denom
    end
    return _lrfep_fragment_statistics(dF, F, influence, identity, n)
end

function _lrfep_fragment_precision(inputs, action)
    lo, hi, input_bits = 0, 0, 53
    for values in inputs, x in values
        value = float(x)
        iszero(value) && continue
        e = exponent(value)
        lo, hi = min(lo, e), max(hi, e)
        input_bits = max(input_bits, precision(value))
    end
    first_action, last_action = extrema(action)
    # Compensated wide sums retain widely separated terms without requiring
    # a significand as long as the entire action-induced exponent gap.
    action_span_bits = ceil(Int, min(16384, _lrfep_fragment_action_gap(last_action, first_action) / log(2)))
    return max(256, 128 + action_span_bits, 2input_bits + 2 * (hi - lo) + action_span_bits + 32)
end
