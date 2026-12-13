"""
    estimate_fragment_normalized_force(a0, da0, w0, dw0, v_int, dv_int)

Estimate the derivative of the ratio `F = E[a0*q]/E[w0*q]` from independent
path samples with `q = exp(-v_int)` and `dq/dh = -dv_int*q`. Return the
derivative `dF`, the ratio `F`, and the centered `influence` vector with
its sample `variance` and linearized standard error `se`. The uniform
variance bound requires normalized spectator-law, moment and denominator hypotheses.
"""
function estimate_fragment_normalized_force(a0, da0, w0, dw0, v_int, dv_int)
    n = length(a0)
    length(da0) == length(w0) == length(dw0) == length(v_int) == length(dv_int) == n ||
        throw(DimensionMismatch("all inputs must have one entry per path"))
    n >= 2 || throw(ArgumentError("at least two independent paths are required"))
    all(x -> all(isfinite, x), (a0, da0, w0, dw0, v_int, dv_int)) ||
        throw(ArgumentError("all path data must be finite"))

    numerator = _lrfep_scaled_fragment_moments(a0, da0, v_int, dv_int)
    denominator = _lrfep_scaled_fragment_moments(w0, dw0, v_int, dv_int)
    if !numerator.lost_value && !denominator.lost_value
        result = _lrfep_fragment_force_moments(numerator, denominator, n)
        result !== nothing && return result
    end

    if any(!iszero, w0)
        bits = _lrfep_fragment_precision((a0, da0, w0, dw0, dv_int, v_int), v_int)
        result = _lrfep_with_precision(bits) do
            _lrfep_fragment_wide_fallback(a0, da0, w0, dw0, v_int, dv_int, n)
        end
        if result !== nothing
            any(x -> eltype(x) <: BigFloat, (a0, da0, w0, dw0, v_int, dv_int)) && return result
            return (dF=Float64(result.dF), F=Float64(result.F),
                influence=Float64.(result.influence), variance=Float64(result.variance), se=Float64(result.se))
        end
    end
    throw(DomainError(mean(denominator.value), "the mean weighted denominator must be finite and nonzero"))
end

"""
    canonical_fragment_force_mixture(Z_act, dF_act, Z_spec, N_tot)

Return `(dF_tot, weights)`. Index `n+1` holds
the data for occupation `n`. Weights align with the active occupations,
including zeros for unavailable allocations.
"""
function canonical_fragment_force_mixture(Z_act::AbstractVector{<:Real},
    dF_act::AbstractVector{<:Real}, Z_spec::AbstractVector{<:Real}, N_tot::Int)
    length(Z_act) == length(dF_act) ||
        throw(DimensionMismatch("dF_act must match the active partition functions"))
    N_tot >= 0 || throw(ArgumentError("N_tot must be nonnegative"))
    all(z -> isfinite(z) && z >= 0, Z_act) && all(z -> isfinite(z) && z >= 0, Z_spec) ||
        throw(ArgumentError("partition functions must be finite and nonnegative"))

    log_weights = fill(-Inf, length(Z_act))
    for i in eachindex(log_weights)
        k = N_tot - (i - 1)
        if 0 <= k < length(Z_spec) && Z_act[i] > 0 && Z_spec[k + 1] > 0
            isfinite(dF_act[i]) || throw(ArgumentError("nonzero allocations require finite derivatives"))
            log_weights[i] = log(Z_act[i]) + log(Z_spec[k + 1])
        end
    end
    maximum_log_weight = maximum(log_weights; init=-Inf)
    isfinite(maximum_log_weight) || throw(DomainError(N_tot, "no nonzero canonical allocation"))
    centered = log_weights .- maximum_log_weight
    weights = exp.(centered)
    normalizer = sum(weights)
    weights ./= normalizer
    # Combine the force magnitude with its allocation before exponentiating.
    # The reported probability may round to zero while its force is representable.
    active = findall(isfinite, centered)
    terms = [centered[i] + _lrfep_logabs(dF_act[i]) for i in active]
    offset = maximum(terms)
    derivative = if any(i -> dF_act[i] > 0, active) && any(i -> dF_act[i] < 0, active)
        # Accumulate the original factors exactly so a cancellation can leave
        # a small residual even when the logarithms of the terms are identical.
        exact(x::Union{Integer,Rational}) = Rational{BigInt}(x)
        exact(x::Real) = Rational{BigInt}(float(x))
        total = zero(Rational{BigInt})
        rate = zero(total)
        for i in active
            weight = exact(Z_act[i]) * exact(Z_spec[N_tot - (i - 1) + 1])
            total += weight
            rate += weight * exact(dF_act[i])
        end
        typeof(offset)(rate / total)
    elseif isfinite(offset)
        scaled = sum(_lrfep_signed_exp(centered[i] + _lrfep_logabs(dF_act[i]) - offset, signbit(dF_act[i]))
            for i in active)
        _lrfep_rescale_signed(scaled / normalizer, offset, exp(offset))
    else
        0.0
    end
    return (dF_tot=derivative, weights=weights)
end
