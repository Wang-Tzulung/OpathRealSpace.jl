"""
    eval_sr_bridge_surrogate(X, Y, mol, dt; kappa=0.5, r_c=1.0)

Positive symmetric first-cumulant approximation.
Integrates the analytic Gaussian-Coulomb means by midpoint quadrature in the
arcsine time coordinate. Configurations have one electron per column.
"""
function eval_sr_bridge_surrogate(X, Y, mol, dt; kappa=0.5, r_c=1.0)
    return exp(_lrfep_log_sr_bridge_surrogate(X, Y, mol, dt, kappa, r_c))
end

function _lrfep_log_sr_bridge_surrogate(X, Y, mol, dt, kappa, r_c)
    x, y, atoms, t, diffusion, rc, charge, bounded, slope = _lrfep_bridge_inputs(X, Y, mol, dt, kappa, r_c)
    panels = _lrfep_bridge_panel_count(t, diffusion, charge, bounded, slope)
    return _lrfep_integrate_sr_bridge(x, y, atoms, t, diffusion, rc, panels)
end

function _lrfep_bridge_panel_count(t, diffusion, charge, bounded, slope)
    iszero(charge + bounded + slope) && return 0
    coulomb_scale = (sqrt(pi) * charge) * (sqrt(t) / sqrt(diffusion))
    # The Gaussian Coulomb means peak at zero displacement. With the
    # arcsine Jacobian this bounds the action by Q*sqrt(pi*t/kappa).
    if iszero(slope) && coulomb_scale + bounded * t <= eps(Float64) / 4
        return 0
    end
    proposed_panels = ceil((7 * sqrt(pi) * charge) / (sqrt(diffusion) * sqrt(t)))
    isfinite(proposed_panels) && proposed_panels < Float64(typemax(Int)) ||
        throw(ArgumentError("short-range surrogate requires too many quadrature panels"))
    return max(1, Int(proposed_panels))
end

@inline function _lrfep_bridge_jacobian_product(scale, t, sine, cosine, potential)
    duration = scale * t
    if isfinite(duration)
        jacobian = duration * sine * cosine
        return iszero(jacobian) ? jacobian : jacobian * potential
    end
    # Pair long times with weak potentials before applying the angular factor.
    impulse = t * potential
    return isfinite(impulse) ? (scale * sine * cosine) * impulse :
        scale * ((t * sine * cosine) * potential)
end

function _lrfep_integrate_sr_bridge(x, y, atoms, t, diffusion, rc, panels)
    iszero(panels) && return zero(t)
    width = oftype(t, pi) / (2 * panels)
    action = zero(t)
    for j in 1:panels
        sine, cosine = sincos((j - oftype(t, 0.5)) * width)
        fraction = sine^2
        sigma2 = 2 * diffusion * t * (sine * cosine)^2
        m = (1 - fraction) .* x .+ fraction .* y
        potential = _lrfep_sr_potential(m, atoms,
            r -> _lrfep_sr_gaussian_mean(r, 2 * sigma2, rc),
            r -> _lrfep_sr_gaussian_mean(r, sigma2, rc),
            (ecp, r) -> _lrfep_ecp_sr_gaussian_mean(ecp, oftype(sigma2, r), sigma2, rc))
        action += _lrfep_bridge_jacobian_product(2, t, sine, cosine, potential)
    end
    # Integrate the time Jacobian across each cell. This recovers the
    # exact action for a constant potential even on a single panel.
    return -sin(width) * action
end
