const _CLOUD_STO3G_EXPS = (3.42525091, 0.62391373, 0.16885540)
const _CLOUD_STO3G_COEFFS = (0.15432897, 0.53532814, 0.44463454)

struct _CloudGaussPrim
    alpha::Float64
    coeff::Float64
    center::NTuple{3,Float64}
end

@inline _cloud_gauss_norm(alpha::Float64) = (2.0 * alpha / Float64(pi))^0.75

function _build_molecular_gaussian_cloud(mol::MolecularSystem, level::Int)
    bfs = Vector{_CloudGaussPrim}[]
    coords = NTuple{3,Float64}[]
    oct_dirs = ((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0),
                (0.0, -1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, -1.0))
    diag_dirs = ((1.0, 1.0, 0.0), (1.0, -1.0, 0.0), (-1.0, 1.0, 0.0),
                 (-1.0, -1.0, 0.0), (0.0, 1.0, 1.0), (0.0, -1.0, -1.0))
    inv_sqrt2 = inv(sqrt(2.0))

    for (ia, at) in enumerate(mol.atoms)
        c = at.center
        d_nn = Inf
        nn_idx = 0
        for (ib, nb) in enumerate(mol.atoms)
            ia == ib && continue
            d = hypot(c[1] - nb.center[1], c[2] - nb.center[2], c[3] - nb.center[3])
            if d < d_nn
                d_nn = d
                nn_idx = ib
            end
        end
        z_eff = max(1.0, effective_Z(at))
        if at.ecp === nothing
            zeta = at.Z > 1.5 ? (at.Z - 0.3125) : max(1.0, at.Z)
            z2 = zeta * zeta
            push!(bfs, [_CloudGaussPrim(a * z2, cf * _cloud_gauss_norm(a * z2), c)
                        for (a, cf) in zip(_CLOUD_STO3G_EXPS, _CLOUD_STO3G_COEFFS)])
            push!(coords, c)
            r_shell = isfinite(d_nn) ? clamp(0.35 * d_nn, 0.25 / zeta, 0.85 / zeta) : 0.55 / zeta
            a_shell = 0.28 * z2
            r_outer = isfinite(d_nn) ? clamp(0.75 * d_nn, 0.65 / zeta, 1.8 / zeta) : 1.25 / zeta
            a_outer = 0.11 * z2
        else
            ecp = at.ecp::GaussianECP
            a0 = clamp(0.22 * z_eff, 0.12, max(0.18, 0.45 * ecp.alpha_loc^2))
            push!(bfs, [_CloudGaussPrim(a0, _cloud_gauss_norm(a0), c)])
            push!(coords, c)
            r_shell = isfinite(d_nn) ? clamp(0.45 * d_nn, 0.65, 1.8) : 1.15 / sqrt(z_eff)
            a_shell = clamp(0.14 * z_eff, 0.08, 0.45)
            r_outer = isfinite(d_nn) ? clamp(0.85 * d_nn, 1.2, 2.8) : 2.1 / sqrt(z_eff)
            a_outer = clamp(0.06 * z_eff, 0.04, 0.22)
        end

        for d in oct_dirs
            pt = (c[1] + r_shell * d[1], c[2] + r_shell * d[2], c[3] + r_shell * d[3])
            push!(bfs, [_CloudGaussPrim(a_shell, _cloud_gauss_norm(a_shell), pt)])
            push!(coords, pt)
        end
        if level >= 1
            ax = if nn_idx > 0
                nb = mol.atoms[nn_idx].center
                vx, vy, vz = nb[1] - c[1], nb[2] - c[2], nb[3] - c[3]
                nm = hypot(vx, vy, vz)
                nm > 1.0e-8 ? (vx / nm, vy / nm, vz / nm) : (0.0, 0.0, 1.0)
            else
                (0.0, 0.0, 1.0)
            end
            for sgn in (1.0, -1.0)
                pt = (c[1] + sgn * r_outer * ax[1],
                      c[2] + sgn * r_outer * ax[2],
                      c[3] + sgn * r_outer * ax[3])
                push!(bfs, [_CloudGaussPrim(a_outer, _cloud_gauss_norm(a_outer), pt)])
                push!(coords, pt)
            end
        end
        if level >= 2
            for d in diag_dirs
                pt = (c[1] + r_outer * inv_sqrt2 * d[1],
                      c[2] + r_outer * inv_sqrt2 * d[2],
                      c[3] + r_outer * inv_sqrt2 * d[3])
                push!(bfs, [_CloudGaussPrim(a_outer, _cloud_gauss_norm(a_outer), pt)])
                push!(coords, pt)
            end
        end
    end

    node_mat = Matrix{Float64}(undef, 3, length(coords))
    @inbounds for (j, pt) in enumerate(coords)
        node_mat[1, j] = pt[1]
        node_mat[2, j] = pt[2]
        node_mat[3, j] = pt[3]
    end
    return (bfs=bfs, nodes=node_mat)
end
