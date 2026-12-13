_lrfep_cloud_phase(z::Real) = sign(z)
function _lrfep_cloud_phase(z::Complex)
    scaled = z / max(abs(real(z)), abs(imag(z)))
    return scaled / abs(scaled)
end

function _lrfep_draw_cloud_phase(rng, component, P)
    (; K, A, powers, root_weights, next_weights) = component
    root = _lrfep_draw_index(rng, root_weights)
    current = root
    phase = one(eltype(K))
    for remaining in P:-1:1
        for next in eachindex(root_weights)
            next_weights[next] = A[current, next] * powers[remaining][next, root]
        end
        next = _lrfep_draw_index(rng, next_weights)
        phase *= _lrfep_cloud_phase(K[current, next])
        current = next
    end
    return phase
end

"""
    run_lrfep_cloud_loop_sampler(K, P; n_samples=2000, seed=42)

Draw independent rooted loops under the exact modulus law.
This samples the collapsed proposal `abs.(K)`; the label-resolved proposal can
have greater spectral frustration. `rel_m2_bound` is the exact population
second-moment ratio, and `empirical_rel_m2` uses the sample mean in its denominator.
"""
function run_lrfep_cloud_loop_sampler(K::AbstractMatrix, P::Int; n_samples::Int=2000, seed::Int=42)
    P >= 1 || throw(ArgumentError("P must be at least one"))
    n_samples >= 2 || throw(ArgumentError("n_samples must be at least two"))
    d = size(K, 1)
    d > 0 && size(K, 2) == d || throw(DimensionMismatch("K must be nonempty and square"))
    transfer = Matrix(float.(K))
    all(isfinite, transfer) || throw(ArgumentError("K must be finite"))
    T = eltype(transfer)
    R = typeof(real(zero(T)))
    spectrum_type = T <: Real ? Float64 : ComplexF64
    components = NamedTuple[]
    log_rho_K, log_rho_A = -Inf, -Inf
    for indices in _lrfep_cloud_components(transfer)
        block = transfer[indices, indices]
        K_scaled, A, shift = _lrfep_scale_cloud_loop(block)
        log_scale = shift * log(2)
        log_rho_K = max(log_rho_K, log_scale + log(_lrfep_spectral_radius(spectrum_type.(K_scaled))))
        log_rho_A = max(log_rho_A, log_scale + log(_lrfep_spectral_radius(Float64.(A))))
        component = _lrfep_cloud_loop_component(block, K_scaled, A, shift, P)
        component === nothing || push!(components, component)
    end
    phi = log_rho_K >= log_rho_A ? 0.0 : -expm1(log_rho_K - log_rho_A)
    if isempty(components)
        return (Z_est=zero(T), Z_se=0.0, Z_exact=zero(T),
                Phi_ex=phi, rel_m2_bound=Inf, empirical_rel_m2=Inf)
    end

    mass_shift = maximum(c -> c.mass_shift, components)
    weights = [R(ldexp(c.mass, c.mass_shift - mass_shift)) for c in components]
    Z_A = sum(weights)
    Z_K, trace_shift = _lrfep_cloud_sum_traces(components, T)
    trace_floor = Z_A * 1e-4
    check_imaginary = T <: Complex && any(c -> any(!isreal, c.K), components)
    if !isfinite(Z_K) || abs(ldexp(real(Z_K), trace_shift - mass_shift)) <= trace_floor ||
            (check_imaginary && abs(ldexp(imag(Z_K), trace_shift - mass_shift)) <= trace_floor)
        Z_K = _lrfep_cloud_wide_trace(components, T, P)
        trace_shift = 0
    end
    rng = Random.Xoshiro(seed)
    samples = Vector{T}(undef, n_samples)
    for sample in eachindex(samples)
        index = length(components) == 1 ? 1 : _lrfep_draw_index(rng, weights)
        samples[sample] = _lrfep_draw_cloud_phase(rng, components[index], P)
    end

    sample_mean = mean(samples)
    signed_fraction, signed_exp = frexp(abs(Z_K))
    relative_moment = iszero(Z_K) ? Inf :
        R(ldexp(Z_A / signed_fraction, mass_shift - trace_shift - signed_exp)^2)
    return (Z_est=_lrfep_cloud_ldexp(Z_A * sample_mean, mass_shift),
            Z_se=ldexp(Z_A * std(samples) / sqrt(n_samples), mass_shift),
            Z_exact=T(_lrfep_cloud_ldexp(Z_K, trace_shift)),
            Phi_ex=phi,
            rel_m2_bound=relative_moment,
            empirical_rel_m2=iszero(sample_mean) ? Inf : mean(abs2, samples) / abs2(sample_mean))
end
