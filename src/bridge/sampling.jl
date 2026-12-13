function _lrfep_bridge_point(rng, X, Y, t, fraction, complement, diffusion)
    sigma = (sqrt(diffusion) * sqrt(t)) * (sqrt(2 * fraction) * sqrt(complement))
    return complement .* X .+ fraction .* Y .+ sigma .* randn(rng, size(X))
end

function _lrfep_ordered_bridge_term(rng, X, Y, t, diffusion, potential, order)
    value = 1.0
    for _ in 1:order
        u = rand(rng)
        while iszero(u)
            u = rand(rng)
        end
        sine, cosine = sincospi(u / 2)
        X = _lrfep_bridge_point(rng, X, Y, t, sine^2, cosine^2, diffusion)
        value *= _lrfep_bridge_jacobian_product(-pi, t, sine, cosine, potential(X))
        t *= cosine^2
    end
    return value
end

function _lrfep_sample_short_bridge(rng, X, Y, t, diffusion, potential)
    first_term = _lrfep_ordered_bridge_term(rng, X, Y, t, diffusion, potential, 1)
    order = 2
    while rand(rng, Bool)
        order += 1
    end
    tail_term = _lrfep_ordered_bridge_term(rng, X, Y, t, diffusion, potential, order)
    return 1 + first_term + ldexp(tail_term, order - 1), 1 + order
end

"""
    sample_sr_bridge_unbiased(X, Y, mol, dt; kappa=0.5, r_c=1.0,
                              rng=Random.default_rng(), return_knots=false)

Unbiased short-range bridge weight using the ordered arcsine estimator. The first-order term uses one point and the independent
geometric tail uses three in expectation. For longer times, first sample a
joint skeleton and apply independent estimators on subbridges of length
at most `1/(4J_c)` for bare Coulomb interactions. Bounded local ECP
terms also contribute to subdivision. A zero-decay linear radial term
has no configuration-uniform second-moment bound from this subdivision.
With `return_knots=true`, return `(weight, n_knots)`.
"""
function sample_sr_bridge_unbiased(X, Y, mol, dt;
    kappa=0.5, r_c=1.0, rng=Random.default_rng(), return_knots::Bool=false
)
    x, y, atoms, t, diffusion, rc, charge, bounded, slope = _lrfep_bridge_inputs(X, Y, mol, dt, kappa, r_c)
    weight = 1.0
    knots = 0
    if !iszero(charge + bounded + slope)
        coulomb_scale = pi * charge * sqrt(t / (2 * diffusion))
        smooth_scale = (pi / 2) * (bounded * t)
        # The Coulomb and bounded terms then have a combined RMS factor
        # at most 1/2 on each subbridge.
        segments = ceil(4 * (coulomb_scale + smooth_scale)^2)
        isfinite(segments) && segments < Float64(typemax(Int)) ||
            throw(ArgumentError("short-range bridge requires too many subsegments"))
        n_segments = max(1, Int(segments))
        segment = t / n_segments
        # Assign a finite value at an interior collision, a null event of the exact bridge.
        sr(r) = iszero(r) ? 0.0 : _lrfep_sr(r, rc)
        potential(B) = _lrfep_sr_potential(B, atoms, sr, sr,
            (ecp, r) -> _lrfep_ecp_sr(ecp, Float64(r), rc))
        for remaining in n_segments:-1:1
            endpoint = if remaining == 1
                y
            else
                knots += 1
                _lrfep_bridge_point(rng, x, y, remaining * segment,
                    1 / remaining, (remaining - 1) / remaining, diffusion)
            end
            factor, count = _lrfep_sample_short_bridge(rng, x, endpoint, segment, diffusion, potential)
            weight *= factor
            knots += count
            x = endpoint
        end
    end
    return return_knots ? (weight=weight, n_knots=knots) : weight
end
