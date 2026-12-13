function _lrfep_cloud_nodes(nodes::AbstractMatrix{<:Real})
    return Matrix{Float64}(_lrfep_check_coordinates(nodes))
end

function _lrfep_cloud_nodes(nodes::AbstractVector)
    isempty(nodes) && throw(ArgumentError("at least one cloud node is required"))
    return _lrfep_cloud_nodes(hcat((collect(x) for x in nodes)...))
end

function _lrfep_cloud_lr(X, atoms, rc, nys)
    nuclear = _lrfep_lr_nuclear(X, atoms, rc)
    if nys === nothing
        pairs = 0.0
        for i in axes(X, 2), j in 1:(i - 1)
            r = hypot(X[1, i] - X[1, j], X[2, i] - X[2, j], X[3, i] - X[3, j])
            pairs += _lrfep_lr(r, rc)
        end
        return nuclear + pairs
    end
    field, self = _lrfep_field_statistics(nys, X)
    return nuclear + (sum(abs2, field) - self) / 2
end

function _lrfep_spectral_radius(matrix)
    values = ishermitian(matrix) ? eigvals(Hermitian(matrix)) : eigvals(matrix)
    return maximum(abs, values)
end

function _lrfep_phi(K, A)
    scale = maximum(A)
    iszero(scale) && return 0.0
    radius = _lrfep_spectral_radius(A ./ scale)
    iszero(radius) && return 0.0
    return clamp(1 - _lrfep_spectral_radius(K ./ scale) / radius, 0.0, 1.0)
end

@inline function _lrfep_cloud_scaled_distance(x, y, diffusion_root)
    delta = x - y
    return isfinite(delta) ? (delta / diffusion_root) / 2 : (x / 2 - y / 2) / diffusion_root
end

@inline _lrfep_cloud_restore_link(value, scale) =
    iszero(value) ? value : copysign(exp(scale + log(abs(value))), value)

function _lrfep_cloud_state_weight(weights, sites)
    fraction, shift = 1.0, 0
    for i in sites
        part, power = frexp(float(weights[i]))
        fraction *= Float64(part)
        shift += power
    end
    return ldexp(fraction, shift)
end

function _lrfep_cloud_wide_link(X, Y, perms, atoms, t, diffusion, rc, log_prefactor)
    low, high = 0, 0
    for coordinates in (X, Y), x in coordinates
        iszero(x) && continue
        e = exponent(x)
        low, high = min(low, e), max(high, e)
    end
    # The first exchange difference can be quadratic in the node spacing.
    bits = max(256, 128 + 2 * (high - low))
    charge = _lrfep_bridge_charge(atoms, size(X, 2))
    bounded, slope = _lrfep_bridge_gaussians(atoms, size(X, 2))
    panels = _lrfep_bridge_panel_count(t, diffusion, charge, bounded, slope)
    return _lrfep_with_precision(bits) do
        x, y = BigFloat.(X), BigFloat.(Y)
        time, kappa, radius = BigFloat.((t, diffusion, rc))
        variance_scale = 4 * kappa * time
        exponents = map(perms) do (perm, _)
            y_perm = view(y, :, perm)
            bridge = _lrfep_integrate_sr_bridge(x, y_perm, atoms, time, kappa, radius, panels)
            return bridge - sum(abs2(a - b) for (a, b) in zip(x, y_perm)) / variance_scale
        end
        lo, hi = extrema(exponents)
        # The parities sum to zero. Subtracting the common baseline before
        # summing resolves small exchange differences without subtracting ones.
        link_weight = hi - lo <= 1 ? expm1 : exp
        signed = sum(parity * link_weight(e - hi) for (e, (_, parity)) in zip(exponents, perms))
        return Float64(_lrfep_cloud_restore_link(signed, BigFloat(log_prefactor) + hi))
    end
end

"""
    build_lrfep_cloud_transfer(nodes, weights, n_up, n_dn, mol, dt;
        r_c=1.0, kappa=0.5, box_omega=1.0, nys=nothing, permutation_resolved=true, P=1)

Construct the finite cloud transfer using the permutation-labelled links with the deterministic short-range bridge surrogate. Nodes are
three-dimensional columns or a vector of points. States use increasing tuples
within each spin, with product quadrature weights. A harmonic endpoint
potential of frequency `box_omega` provides confinement.
Clouds are limited to 1024 states and 2^20 state-pair permutation links.

With `permutation_resolved=true`, `A` sums the positive permutation links.
With `false`, `A = abs.(K)` after summing the signed links. `Phi_ex` uses the
returned `A`. The finite-horizon diagnostic `frustration_ok` uses
`P * Phi_ex <= log(max(2, P))`. The bridge surrogate defines an approximate
transfer and can differ from the exact short-range kernel in the continuum limit.
"""
function build_lrfep_cloud_transfer(nodes, weights, n_up::Int, n_dn::Int, mol, dt;
    r_c=1.0, kappa=0.5, box_omega=1.0, nys=nothing, permutation_resolved::Bool=true, P::Int=1
)
    atoms = _lrfep_scalar_atoms(mol)
    points = _lrfep_cloud_nodes(nodes)
    n_sites = size(points, 2)
    0 <= n_up <= n_sites && 0 <= n_dn <= n_sites && n_up + n_dn > 0 ||
        throw(ArgumentError("invalid cloud spin counts for the number of nodes"))
    n_states = _lrfep_cloud_transfer_size(n_sites, n_up, n_dn)
    n_states === nothing && throw(ArgumentError("the spin sector exceeds the real-space dense cloud budget"))
    length(Set(Tuple(x) for x in eachcol(points))) == n_sites ||
        throw(ArgumentError("cloud nodes must be distinct"))
    length(weights) == n_sites || throw(DimensionMismatch("one weight is required per site"))
    all(w -> isfinite(w) && w > 0, weights) || throw(ArgumentError("cloud weights must be finite and positive"))
    P >= 1 || throw(ArgumentError("P must be at least one"))
    time = _lrfep_positive(dt, "dt")
    diffusion = _lrfep_positive(kappa, "kappa")
    rc = _lrfep_positive(r_c, "r_c")
    omega = Float64(box_omega)
    isfinite(omega) && omega >= 0 || throw(ArgumentError("box_omega must be finite and nonnegative"))
    if nys !== nothing
        nys isa PaddedErfNystrom || throw(ArgumentError("nys must be a PaddedErfNystrom"))
        nys.r_c == rc || throw(ArgumentError("cloud and Nyström split radii must agree"))
    end

    up_states = _lrfep_cloud_subsets(n_sites, n_up)
    down_states = _lrfep_cloud_subsets(n_sites, n_dn)
    states = [let sites = vcat(up, dn)
                  (up=up, dn=dn, X=points[:, sites], weight=_lrfep_cloud_state_weight(weights, sites))
              end for up in up_states for dn in down_states]
    K = zeros(n_states, n_states)
    A = similar(K)
    log_weights = Float64.(log.(weights))
    log_endpoint = map(states) do state
        confinement = iszero(omega) ? 0.0 : sum(x -> abs2(omega * x), state.X) / 2
        sum(i -> log_weights[i], vcat(state.up, state.dn)) / 2 -
            (time / 2) * (confinement + _lrfep_cloud_lr(state.X, atoms, rc, nys))
    end
    perms = [(vcat(up, n_up .+ dn), sign_up * sign_dn)
             for (up, sign_up) in _lrfep_cloud_permutations(n_up)
             for (dn, sign_dn) in _lrfep_cloud_permutations(n_dn)]
    has_exchange = any(last(perm) < 0 for perm in perms)
    diffusion_root = sqrt(diffusion) * sqrt(time)
    log_norm = -1.5 * (n_up + n_dn) * (log(4pi) + log(diffusion) + log(time))
    exponents = Vector{Float64}(undef, length(perms))
    for j in eachindex(states), i in 1:j
        X, Y = states[i].X, states[j].X
        for (k, (perm, _)) in enumerate(perms)
            Y_perm = view(Y, :, perm)
            distance_exp = sum(abs2(_lrfep_cloud_scaled_distance(x, y, diffusion_root))
                for (x, y) in zip(X, Y_perm))
            exponents[k] = _lrfep_log_sr_bridge_surrogate(X, Y_perm, mol, time, diffusion, rc) -
                distance_exp
        end
        max_exp = maximum(exponents)
        if max_exp == -Inf
            K[i, j] = K[j, i] = A[i, j] = A[j, i] = 0.0
            continue
        end
        signed = 0.0
        positive = 0.0
        for (exponent, (_, parity)) in zip(exponents, perms)
            link = exp(exponent - max_exp)
            signed += parity * link
            positive += link
        end
        log_prefactor = log_norm + log_endpoint[i] + log_endpoint[j]
        scale = log_prefactor + max_exp
        K[i, j] = K[j, i] = if has_exchange && abs(signed) <= 1e-6 * positive
            _lrfep_cloud_wide_link(X, Y, perms, atoms, time, diffusion, rc, log_prefactor)
        else
            _lrfep_cloud_restore_link(signed, scale)
        end
        A[i, j] = A[j, i] = permutation_resolved ? _lrfep_cloud_restore_link(positive, scale) : abs(K[i, j])
    end
    all(isfinite, K) && all(isfinite, A) || throw(ArgumentError("cloud transfer exceeds floating-point range"))
    phi = _lrfep_phi(K, A)
    return (K=K, A=A, Phi_ex=phi, states=states, frustration_ok=P * phi <= log(max(2, P)))
end
