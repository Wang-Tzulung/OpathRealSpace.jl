@inline _lrfep_cloud_ldexp(x::Real, shift) = ldexp(x, shift)
@inline _lrfep_cloud_ldexp(x::Complex, shift) = complex(ldexp(real(x), shift), ldexp(imag(x), shift))

_lrfep_cloud_min_positive(M) = minimum((x for x in M if x > 0); init=eltype(M)(Inf))

function _lrfep_cloud_small_component(K::AbstractMatrix{Complex{T}}, shift) where {T}
    return any(K) do z
        (!iszero(real(z)) && abs(ldexp(real(z), -shift)) < floatmin(T)) ||
            (!iszero(imag(z)) && abs(ldexp(imag(z), -shift)) < floatmin(T))
    end
end

_lrfep_cloud_small_component(K::AbstractMatrix{<:Real}, shift) = false

function _lrfep_scale_cloud_loop(K)
    A = abs.(K)
    scale = maximum(A)
    # A positive diagonal similarity preserves both spectra, every
    # closed-walk weight, and all link phases.
    edge_min = _lrfep_cloud_min_positive(A)
    threshold = scale * sqrt(floatmin(eltype(A)))
    if !isfinite(scale) || ldexp(edge_min, -exponent(scale)) < floatmin(eltype(A)) ||
        (edge_min < threshold && !ishermitian(K)) || _lrfep_cloud_small_component(K, exponent(scale))
        balanced = big.(K)
        _lrfep_balance!(balanced)
        A = abs.(balanced)
        K, scale = balanced, maximum(A)
    end
    shift = exponent(scale)
    return _lrfep_cloud_ldexp.(K, -shift), ldexp.(A, -shift), shift
end

function _lrfep_cloud_power_step(transfer, previous)
    power = transfer * previous
    scale = maximum(abs, power)
    shift = iszero(scale) ? 0 : exponent(scale)
    if !iszero(shift)
        power .= _lrfep_cloud_ldexp.(power, -shift)
    end
    return power, shift
end

function _lrfep_cloud_modulus_powers(A, P)
    d = size(A, 1)
    powers = Vector{typeof(A)}(undef, P + 1)
    powers[1] = Matrix{eltype(A)}(I, d, d)
    edge_min = _lrfep_cloud_min_positive(A)
    # Each input power has maximum entry below two. Allow room for the
    # next normalizing shift when checking for small positive products.
    floor = ldexp(floatmin(eltype(A)), exponent(float(d)) + 2)
    total_shift = 0
    for s in 1:P
        # The positive products are also the sampling weights. Retry with
        # wide exponents if a continuation could fall below the normal range.
        if edge_min * _lrfep_cloud_min_positive(powers[s]) < floor
            return nothing
        end
        powers[s + 1], shift = _lrfep_cloud_power_step(A, powers[s])
        total_shift += shift
    end
    return powers, total_shift
end

function _lrfep_cloud_signed_power(K, P)
    d = size(K, 1)
    product = Matrix{eltype(K)}(I, d, d)
    power = K
    power_shift, total_shift = 0, 0
    while true
        if isodd(P)
            product, step_shift = _lrfep_cloud_power_step(power, product)
            total_shift += power_shift + step_shift
        end
        P >>= 1
        iszero(P) && return tr(product), total_shift
        power, step_shift = _lrfep_cloud_power_step(power, power)
        power_shift = 2 * power_shift + step_shift
    end
end

function _lrfep_cloud_loop_component(K, K_scaled, A, shift, P)
    powered = _lrfep_cloud_modulus_powers(A, P)
    if powered === nothing
        K_scaled, A = big.(K_scaled), big.(A)
        powered = _lrfep_cloud_modulus_powers(A, P)
    end
    powers, power_shift = powered
    root_weights = diag(powers[end])
    mass = sum(root_weights)
    iszero(mass) && return nothing
    mass_fraction, mass_exp = frexp(mass)

    # The signed power can decay faster than the modulus power, so it
    # accumulates its own binary exponent.
    trace_shift = power_shift
    signed_trace = mass
    if K_scaled != A
        signed_trace, trace_shift = _lrfep_cloud_signed_power(K_scaled, P)
    end
    return (K=K, A=A, powers=powers, root_weights=root_weights, mass=mass_fraction,
        next_weights=similar(root_weights),
        mass_shift=mass_exp + power_shift + P * shift,
        signed_trace=signed_trace, trace_shift=trace_shift + P * shift)
end

function _lrfep_cloud_sum_traces(components, ::Type{T}) where {T}
    if length(components) == 1
        component = only(components)
        return component.signed_trace, component.trace_shift
    end
    # Using the physical binary exponents keeps a small component available
    # when larger signed contributions cancel.
    function sum_part(part)
        terms = [ldexp(BigFloat(part(c.signed_trace)), c.trace_shift) for c in components]
        sort!(terms; by=abs, rev=true)
        return foldl(+, terms)
    end
    return T <: Real ? (sum_part(real), 0) : (complex(sum_part(real), sum_part(imag)), 0)
end

function _lrfep_cloud_wide_trace(components, ::Type{T}, P) where {T}
    low, high, input_bits = typemax(Int), typemin(Int), 0
    for component in components, entry in component.K, value in (real(entry), imag(entry))
        iszero(value) && continue
        e = exponent(value)
        low, high = min(low, e), max(high, e)
        input_bits = max(input_bits, precision(value))
    end
    d = sum(c -> size(c.K, 1), components)
    # Each scalar component of a degree-P trace expands into at most
    # (2d)^P products on a common binary lattice.
    bits = max(256, P * (input_bits + high - low + exponent(float(d)) + 2))
    W = T <: Real ? BigFloat : Complex{BigFloat}
    return _lrfep_with_precision(bits) do
        sum(c -> tr(W.(c.K)^P), components)
    end
end
