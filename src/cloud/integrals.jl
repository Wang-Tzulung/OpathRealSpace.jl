@inline function _cloud_boys0(x::Float64)::Float64
    x < 1.0e-7 && return 1.0 - x / 3.0 + (x * x) / 10.0 - (x * x * x) / 42.0
    sr = sqrt(x)
    return 0.5 * sqrt(Float64(pi)) * _erf_real(sr) / sr
end

@inline function _cloud_prim_1e(pa::_CloudGaussPrim, pb::_CloudGaussPrim, mol::MolecularSystem, omega::Float64)
    a = pa.alpha
    b = pb.alpha
    p = a + b
    mu = a * b / p
    dx = pa.center[1] - pb.center[1]
    dy = pa.center[2] - pb.center[2]
    dz = pa.center[3] - pb.center[3]
    rab2 = dx * dx + dy * dy + dz * dz
    k_ab = exp(-mu * rab2)
    s = (Float64(pi) / p)^1.5 * k_ab
    t = mu * (3.0 - 2.0 * mu * rab2) * s
    px = (a * pa.center[1] + b * pb.center[1]) / p
    py = (a * pa.center[2] + b * pb.center[2]) / p
    pz = (a * pa.center[3] + b * pb.center[3]) / p
    v = 0.0
    if omega > 0.0
        v += 0.5 * (omega * omega) * ((px * px + py * py + pz * pz) + 1.5 / p) * s
    end
    sig2 = 1.0 / (2.0 * p)
    for at in mol.atoms
        rP = hypot(px - at.center[1], py - at.center[2], pz - at.center[3])
        if at.ecp !== nothing
            v += s * _eval_local_ecp_gaussian_conv(at.ecp::GaussianECP, rP, sig2)
        elseif !iszero(at.Z)
            v -= at.Z * (2.0 * Float64(pi) / p) * k_ab * _cloud_boys0(p * rP * rP)
        end
    end
    cprod = pa.coeff * pb.coeff
    return (cprod * s, cprod * (t + v))
end

@inline function _cloud_prim_2e(pa::_CloudGaussPrim, pc::_CloudGaussPrim, pb::_CloudGaussPrim, pd::_CloudGaussPrim)
    # Chemist integral (a c | b d): electron 1 on (a, c), electron 2 on (b, d).
    p = pa.alpha + pc.alpha
    q = pb.alpha + pd.alpha
    mu_p = pa.alpha * pc.alpha / p
    mu_q = pb.alpha * pd.alpha / q
    rab2 = (pa.center[1] - pc.center[1])^2 + (pa.center[2] - pc.center[2])^2 + (pa.center[3] - pc.center[3])^2
    rcd2 = (pb.center[1] - pd.center[1])^2 + (pb.center[2] - pd.center[2])^2 + (pb.center[3] - pd.center[3])^2
    ee = mu_p * rab2 + mu_q * rcd2
    ee > 60.0 && return 0.0
    px = (pa.alpha * pa.center[1] + pc.alpha * pc.center[1]) / p
    py = (pa.alpha * pa.center[2] + pc.alpha * pc.center[2]) / p
    pz = (pa.alpha * pa.center[3] + pc.alpha * pc.center[3]) / p
    qx = (pb.alpha * pb.center[1] + pd.alpha * pd.center[1]) / q
    qy = (pb.alpha * pb.center[2] + pd.alpha * pd.center[2]) / q
    qz = (pb.alpha * pb.center[3] + pd.alpha * pd.center[3]) / q
    rpq2 = (px - qx)^2 + (py - qy)^2 + (pz - qz)^2
    rho = p * q / (p + q)
    pref = 2.0 * (Float64(pi)^2.5) / (p * q * sqrt(p + q))
    return (pa.coeff * pc.coeff * pb.coeff * pd.coeff) * pref * exp(-ee) * _cloud_boys0(rho * rpq2)
end


# Keep the AO pair order (a,c | b,d). Interchanging the two pairs leaves
# the Coulomb integral unchanged, including for contracted primitives.
function _cloud_repulsion(bfs)
    nb = length(bfs)
    pairs = [(a, c) for c in 1:nb for a in 1:c]
    eri = Array{Float64}(undef, nb, nb, nb, nb)
    for (j, (b, d)) in enumerate(pairs), i in 1:j
        a, c = pairs[i]
        value = 0.0
        for pa in bfs[a], pc in bfs[c], pb in bfs[b], pd in bfs[d]
            value += _cloud_prim_2e(pa, pc, pb, pd)
        end
        for (p, q) in ((a, c), (c, a)), (r, s) in ((b, d), (d, b))
            eri[p, q, r, s] = eri[r, s, p, q] = value
        end
    end
    return eri
end

# Rotate the first AO index to the end after each contraction. Four
# rotations restore (p,q | r,s), even when overlap filtering removes columns.
function _cloud_rotate_eri(eri, X)
    nb, k = size(X)
    for _ in 1:4
        tail = Base.tail(size(eri))
        contracted = transpose(X) * reshape(eri, nb, :)
        eri = permutedims(reshape(contracted, k, tail...), (2, 3, 4, 1))
    end
    return eri
end
