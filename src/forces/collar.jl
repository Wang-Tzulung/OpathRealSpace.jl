function _lrfep_check_collar(r_in, r_out)
    inner, outer = Float64(r_in), Float64(r_out)
    0 <= inner < outer && isfinite(outer) ||
        throw(ArgumentError("collar radii must be finite with 0 <= r_in < r_out"))
    return inner, outer
end

@inline function _lrfep_collar(r, inner, outer)
    r <= inner && return 1.0, 0.0
    r >= outer && return 0.0, 0.0
    width = outer - inner
    s = (r - inner) / width
    remaining = (outer - r) / width
    value = remaining^3 * (1 + 3s + 6s^2)
    scaled_derivative = -30 * s^2 * remaining^2
    return value, scaled_derivative
end

"""
    rigid_collar_warp(x, center, u_vel; r_in=0.25, r_out=1.0)

Return `(v, div_v, jac_v)` of the C² quintic collar. The velocity is
constant and equal to `u_vel` in the inner ball and vanishes outside the
outer ball. Jacobian rows index velocity components and columns index
spatial coordinates.
"""
function rigid_collar_warp(x::AbstractVector{<:Real}, center::AbstractVector{<:Real},
    u_vel::AbstractVector{<:Real}; r_in::Real=0.25, r_out::Real=1.0)
    length(x) == length(center) == length(u_vel) == 3 ||
        throw(DimensionMismatch("x, center, and u_vel must have three components"))
    all(isfinite, x) && all(isfinite, center) && all(isfinite, u_vel) ||
        throw(ArgumentError("x, center, and u_vel must be finite"))
    inner, outer = _lrfep_check_collar(r_in, r_out)
    offset = float.(x) .- center
    radius = hypot(offset...)
    eta, radial = _lrfep_collar(radius, inner, outer)
    jacobian = iszero(radial) ? u_vel * transpose(zero(offset)) :
        ((radial .* u_vel) * transpose(offset ./ radius)) ./ (outer - inner)
    return (v=eta .* u_vel, div_v=sum(diag(jacobian)), jac_v=jacobian)
end

function _lrfep_collar_configuration(X, center, u, inner, outer)
    velocity = Matrix{Float64}(undef, size(X))
    divergence = 0.0
    for i in axes(X, 2)
        dx, dy, dz = X[1, i] - center[1], X[2, i] - center[2], X[3, i] - center[3]
        radius = hypot(dx, dy, dz)
        eta, radial = _lrfep_collar(radius, inner, outer)
        for j in 1:3
            velocity[j, i] = eta * u[j]
        end
        if !iszero(radial)
            divergence += (radial * (u[1] * (dx / radius) + u[2] * (dy / radius) + u[3] * (dz / radius))) /
                (outer - inner)
        end
    end
    return velocity, divergence
end
