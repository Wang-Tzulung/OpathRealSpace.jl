function _lrfep_centered_step_score(X, Y, vX, vY, endpoint_delta, endpoint_dvel, dt, t, diffusion)
    # Centering both increments cancels the endpoint heat-kernel score after
    # summing over all steps. This avoids subtracting large Gaussian actions.
    fraction = dt / t
    score = 0.0
    for i in eachindex(X, Y, vX, vY, endpoint_delta, endpoint_dvel)
        dx = Y[i] - X[i] - fraction * endpoint_delta[i]
        dv = vY[i] - vX[i] - fraction * endpoint_dvel[i]
        iszero(dv) && continue
        score += (dx / dt) * dv
    end
    return -score / (2 * diffusion)
end

"""
    sample_sr_bridge_force_unbiased(X, Y, mol, atom_idx, u_vel, dt;
        kappa=0.5, r_c=1.0, r_in=0.25, r_out=1.0, rng=Random.GLOBAL_RNG)

Estimate the exact short-range Coulomb bridge factor and its directional
derivative under the simultaneous collar transport of both endpoints and
displacement of nucleus `atom_idx` along `u_vel`. Return
`(b_est, db_dh_est, n_knots)`. The ordered arcsine expansion uses geometric order with mean two and requires
`π² Q_c² dt/(2kappa) <= 1/8`, where `Q_c` sums the absolute pair charges.
Bounded local ECP Gaussian terms also contribute to the duration check. A
zero-decay linear radial term has no configuration-uniform bound from this check.
Any other bare charged nucleus must lie outside the open collar support
for a nonzero velocity. Electron configurations have one electron per column.
"""
function sample_sr_bridge_force_unbiased(X, Y, mol::MolecularSystem, atom_idx::Integer, u_vel, dt;
    kappa=0.5, r_c=1.0, r_in=0.25, r_out=1.0, rng=Random.GLOBAL_RNG)
    x, y, atoms, t, diffusion, rc, charge, bounded, slope = _lrfep_bridge_inputs(X, Y, mol, dt, kappa, r_c)
    checkbounds(atoms, atom_idx)
    length(u_vel) == 3 || throw(DimensionMismatch("u_vel must have three components"))
    u = (Float64(u_vel[1]), Float64(u_vel[2]), Float64(u_vel[3]))
    all(isfinite, u) || throw(ArgumentError("u_vel must be finite"))
    inner, outer = _lrfep_check_collar(r_in, r_out)
    center = atoms[atom_idx].center
    if !all(iszero, u)
        for (j, atom) in enumerate(atoms)
            (j == atom_idx || atom.ecp !== nothing || iszero(effective_Z(atom))) && continue
            distance = hypot((atom.center .- center)...)
            distance >= outer ||
                throw(ArgumentError("r_out must not extend past another charged nucleus"))
        end
    end
    iszero(charge + bounded + slope) && return (b_est=1.0, db_dh_est=0.0, n_knots=0)
    coulomb_scale = pi * charge * sqrt(t / (2 * diffusion))
    smooth_scale = (pi / 2) * (bounded * t)
    coulomb_scale + smooth_scale <= sqrt(1 / 8) ||
        throw(ArgumentError("bridge duration exceeds the short-range force bound (reduce dt)"))

    order = 1
    while rand(rng, Bool)
        order += 1
    end
    vX, _ = _lrfep_collar_configuration(x, center, u, inner, outer)
    vY, _ = _lrfep_collar_configuration(y, center, u, inner, outer)
    endpoint_delta, endpoint_dvel = y - x, vY - vX
    value, derivative, score = 1.0, 0.0, 0.0
    remaining = t
    for _ in 1:order
        draw = rand(rng)
        while iszero(draw)
            draw = rand(rng)
        end
        sine, cosine = sincospi(draw / 2)
        ds = remaining * sine^2
        point = _lrfep_bridge_point(rng, x, y, remaining, sine^2, cosine^2, diffusion)
        velocity, divergence = _lrfep_collar_configuration(point, center, u, inner, outer)
        score += _lrfep_centered_step_score(x, point, vX, velocity,
            endpoint_delta, endpoint_dvel, ds, t, diffusion) + divergence
        potential, rate = _lrfep_sr_potential_material(point, velocity, atoms, atom_idx, u, rc)
        # One factor of two per knot absorbs the inverse geometric probability.
        factor = _lrfep_bridge_jacobian_product(-2 * pi, remaining, sine, cosine, potential)
        weighted_rate = iszero(value) || iszero(rate) ? 0.0 :
            _lrfep_bridge_jacobian_product(-2 * pi, remaining, sine, cosine, rate)
        derivative = (iszero(derivative) ? derivative : derivative * factor) +
            (iszero(weighted_rate) ? 0.0 : value * weighted_rate)
        value = iszero(value) ? value : value * factor
        x, vX = point, velocity
        remaining *= cosine^2
    end
    score += _lrfep_centered_step_score(x, y, vX, vY, endpoint_delta, endpoint_dvel, remaining, t, diffusion)
    return (b_est=1 + value, db_dh_est=derivative + (iszero(value) ? value : value * score), n_knots=order)
end
