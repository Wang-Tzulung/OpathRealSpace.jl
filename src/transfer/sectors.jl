function _lrfep_cloud_subsets(n_sites, n_particles)
    subsets = Vector{Int}[]
    indices = Vector{Int}(undef, n_particles)
    function add_subsets!(slot, first_site)
        if slot > n_particles
            push!(subsets, copy(indices))
            return
        end
        for i in first_site:(n_sites - (n_particles - slot))
            indices[slot] = i
            add_subsets!(slot + 1, i + 1)
        end
    end
    add_subsets!(1, 1)
    return subsets
end

function _lrfep_cloud_permutations(n_particles)
    n_particles == 0 && return [(Int[], 1)]
    return [(perm, permutation_sign(perm)) for perm in all_permutations(n_particles)]
end

function _lrfep_cloud_transfer_size(n_sites, n_up, n_dn)
    # Match the spin limit of all_permutations and bound the dense matrices
    # and the number of bridge evaluations before constructing either.
    0 <= min(n_up, n_dn) && max(n_up, n_dn) <= min(n_sites, 8) || return nothing
    states = binomial(big(n_sites), n_up) * binomial(big(n_sites), n_dn)
    states <= 1024 || return nothing
    links = states * (states + 1) ÷ 2 * factorial(n_up) * factorial(n_dn)
    return links <= 2^20 ? Int(states) : nothing
end
