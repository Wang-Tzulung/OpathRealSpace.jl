@inline function _cloud_single_exc_sign(occ_i::Vector{Int}, occ_j::Vector{Int}, hole::Int, part::Int)::Float64
    pi_pos = findfirst(==(hole), occ_i)::Int
    pj_pos = findfirst(==(part), occ_j)::Int
    return iseven(pi_pos + pj_pos) ? 1.0 : -1.0
end

@inline function _cloud_double_exc_sign(occ_i::Vector{Int}, p1::Int, p2::Int, q1::Int, q2::Int)::Float64
    tmp = copy(occ_i)
    tmp[findfirst(==(p1), tmp)::Int] = q1
    tmp[findfirst(==(p2), tmp)::Int] = q2
    inv_cnt = 0
    @inbounds for b in 2:length(tmp), a in 1:(b - 1)
        tmp[a] > tmp[b] && (inv_cnt += 1)
    end
    return iseven(inv_cnt) ? 1.0 : -1.0
end

# Slater–Condon matrix in the fixed (n_up, n_dn) determinant sector.
function _cloud_sector_matrix(h_mo, eri_mo, n_up, n_dn)
    k = size(h_mo, 1)
    up_dets = _lrfep_cloud_subsets(k, n_up)
    dn_dets = _lrfep_cloud_subsets(k, n_dn)
    nu = length(up_dets)
    nd = length(dn_dets)
    n_st = nu * nd
    H_elec = zeros(n_st, n_st)

    @inbounds for jd in 1:nd, ju in 1:nu
        col = ju + (jd - 1) * nu
        ou_j = up_dets[ju]
        od_j = dn_dets[jd]
        for id in 1:nd, iu in 1:nu
            row = iu + (id - 1) * nu
            row > col && continue
            ou_i = up_dets[iu]
            od_i = dn_dets[id]
            du_h = setdiff(ou_i, ou_j)
            du_p = setdiff(ou_j, ou_i)
            dd_h = setdiff(od_i, od_j)
            dd_p = setdiff(od_j, od_i)
            n_exc = length(du_h) + length(dd_h)
            n_exc > 2 && continue

            val = 0.0
            if n_exc == 0
                for p in ou_i
                    val += h_mo[p, p]
                end
                for p in od_i
                    val += h_mo[p, p]
                end
                for bi in 2:length(ou_i), ai in 1:(bi - 1)
                    p = ou_i[ai]; q = ou_i[bi]
                    val += eri_mo[p, p, q, q] - eri_mo[p, q, q, p]
                end
                for bi in 2:length(od_i), ai in 1:(bi - 1)
                    p = od_i[ai]; q = od_i[bi]
                    val += eri_mo[p, p, q, q] - eri_mo[p, q, q, p]
                end
                for p in ou_i, q in od_i
                    val += eri_mo[p, p, q, q]
                end
            elseif length(du_h) == 1 && isempty(dd_h)
                p = du_h[1]; q = du_p[1]
                v1 = h_mo[p, q]
                for r in intersect(ou_i, ou_j)
                    v1 += eri_mo[p, q, r, r] - eri_mo[p, r, r, q]
                end
                for r in od_i
                    v1 += eri_mo[p, q, r, r]
                end
                val = _cloud_single_exc_sign(ou_i, ou_j, p, q) * v1
            elseif isempty(du_h) && length(dd_h) == 1
                p = dd_h[1]; q = dd_p[1]
                v1 = h_mo[p, q]
                for r in intersect(od_i, od_j)
                    v1 += eri_mo[p, q, r, r] - eri_mo[p, r, r, q]
                end
                for r in ou_i
                    v1 += eri_mo[p, q, r, r]
                end
                val = _cloud_single_exc_sign(od_i, od_j, p, q) * v1
            elseif length(du_h) == 1 && length(dd_h) == 1
                p = du_h[1]; q = du_p[1]; r = dd_h[1]; s = dd_p[1]
                sgn = _cloud_single_exc_sign(ou_i, ou_j, p, q) * _cloud_single_exc_sign(od_i, od_j, r, s)
                val = sgn * eri_mo[p, q, r, s]
            elseif length(du_h) == 2
                p1, p2 = du_h[1], du_h[2]
                q1, q2 = du_p[1], du_p[2]
                val = _cloud_double_exc_sign(ou_i, p1, p2, q1, q2) * (eri_mo[p1, q1, p2, q2] - eri_mo[p1, q2, p2, q1])
            elseif length(dd_h) == 2
                p1, p2 = dd_h[1], dd_h[2]
                q1, q2 = dd_p[1], dd_p[2]
                val = _cloud_double_exc_sign(od_i, p1, p2, q1, q2) * (eri_mo[p1, q1, p2, q2] - eri_mo[p1, q2, p2, q1])
            end
            H_elec[row, col] = H_elec[col, row] = val
        end
    end
    return Symmetric(H_elec)
end
