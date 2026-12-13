@inline function _lrfep_sr_material(dx, dy, dz, vx, vy, vz, rc)
    r = hypot(dx, dy, dz)
    # Interior collisions have zero probability under the Gaussian bridge.
    iszero(r) && return 0.0, 0.0
    potential = _lrfep_sr(r, rc)
    radial_velocity = (dx / r) * vx + (dy / r) * vy + (dz / r) * vz
    derivative = iszero(radial_velocity) ? 0.0 :
        -(potential + 2 / (sqrt(pi) * rc) * exp(-(r / rc)^2)) * (radial_velocity / r)
    return potential, derivative
end

@inline function _lrfep_erf_radial_series(r, inv_width)
    x = r * inv_width
    coefficient = (2 / sqrt(pi)) * (-2 / 3 + x^2 * (2 / 5 - x^2 / 7))
    return inv_width * ((coefficient * x) * inv_width)
end

@inline function _lrfep_ecp_sr_material(ecp, dx, dy, dz, vx, vy, vz, rc)
    r = hypot(dx, dy, dz)
    screen = _lrfep_ecp_sr_screen(ecp, r, rc)
    alpha, z = ecp.alpha_loc, ecp.Z_val
    u = r / rc
    radial = if iszero(r) || iszero(z)
        0.0
    elseif ecp.screen_type === :erf
        a = alpha * r
        if max(u, a) < 1e-3
            z * (_lrfep_erf_radial_series(r, inv(rc)) - _lrfep_erf_radial_series(r, alpha))
        else
            screened_rate = a > 28.0 ? 0.0 : alpha * exp(-a^2)
            ((2z / sqrt(pi)) * (exp(-u^2) / rc - screened_rate) - screen) / r
        end
    else
        root_alpha = sqrt(alpha)
        sr = root_alpha * r
        a = sr * sr
        if u < 1e-3 && a < 1e-6
            screened_rate = alpha * (1 + a * (-1.5 + a * (5 / 6 - 7a / 24)))
            z * (_lrfep_erf_radial_series(r, inv(rc)) - screened_rate)
        else
            screened_rate = !isfinite(a) || a > 750.0 ? 0.0 :
                (2 * root_alpha) * (sr * exp(-a))
            (z * ((2 / sqrt(pi)) * exp(-u^2) / rc - screened_rate) - screen) / r
        end
    end
    potential = screen
    for (a, gamma, power) in zip(ecp.gauss_A, ecp.gauss_gamma, ecp.gauss_powers)
        iszero(a) && continue
        if iszero(gamma)
            potential += power == 0 ? a : a * r
            power == 1 && (radial += a)
            continue
        end
        root_gamma = sqrt(gamma)
        scaled_radius = root_gamma * r
        attenuation = scaled_radius^2
        isfinite(attenuation) || continue
        decay = exp(-attenuation)
        gaussian = a * decay
        if decay < floatmin(Float64) || abs(gaussian) < floatmin(Float64)
            # Include the derivative's radial factors before rounding the tail.
            log_g = log(abs(a)) - attenuation
            if power == 0
                potential += copysign(exp(log_g), a)
                radial -= copysign(exp(log_g + log(2 * root_gamma) + log(scaled_radius)), a)
            else
                potential += copysign(exp(log_g + log(r)), a)
                slope = 0.5 - attenuation
                radial += flipsign(copysign(exp(log_g + log(2.0) + log(abs(slope))), a), slope)
            end
        elseif power == 0
            potential += gaussian
            radial_scale = gaussian * scaled_radius
            radial -= abs(radial_scale) < floatmin(Float64) ?
                gaussian * ((2 * root_gamma) * scaled_radius) : (2 * root_gamma) * radial_scale
        else
            potential += gaussian * r
            radial += gaussian * (1 - 2attenuation)
        end
    end
    iszero(r) && return potential, 0.0
    radial_velocity = (dx / r) * vx + (dy / r) * vy + (dz / r) * vz
    return potential, iszero(radial_velocity) ? 0.0 : radial * radial_velocity
end

function _lrfep_sr_potential_material(X, velocity, atoms, atom_idx, u, rc)
    potential, derivative = 0.0, 0.0
    for i in axes(X, 2)
        x, y, z = X[1, i], X[2, i], X[3, i]
        vx, vy, vz = velocity[1, i], velocity[2, i], velocity[3, i]
        for j in 1:(i - 1)
            value, rate = _lrfep_sr_material(x - X[1, j], y - X[2, j], z - X[3, j],
                vx - velocity[1, j], vy - velocity[2, j], vz - velocity[3, j], rc)
            potential += value
            derivative += rate
        end
        for (j, atom) in enumerate(atoms)
            nu = j == atom_idx ? u : (0.0, 0.0, 0.0)
            dx, dy, dz = x - atom.center[1], y - atom.center[2], z - atom.center[3]
            dvx, dvy, dvz = vx - nu[1], vy - nu[2], vz - nu[3]
            if atom.ecp !== nothing
                value, rate = _lrfep_ecp_sr_material(atom.ecp, dx, dy, dz, dvx, dvy, dvz, rc)
                potential += value
                derivative += rate
            elseif !iszero(effective_Z(atom))
                value, rate = _lrfep_sr_material(dx, dy, dz, dvx, dvy, dvz, rc)
                potential -= effective_Z(atom) * value
                derivative -= effective_Z(atom) * rate
            end
        end
    end
    return potential, derivative
end
