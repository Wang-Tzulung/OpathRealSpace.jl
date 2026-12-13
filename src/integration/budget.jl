const _CLOUD_BYTES = 256 * 1024^2

_lrfep_cloud_sites_per_atom(level) = level == 0 ? 7 : level == 1 ? 9 : 15
_lrfep_cloud_ground_loop_count(c) = min(c.P, 16)

function OpathFrontend._lrfep_auto_realspace(system::MolecularSystem, prob)
    _lrfep_has_ecp(system) || return false
    sites = length(system.atoms) * _lrfep_cloud_sites_per_atom(prob.config.level)
    return _lrfep_cloud_fits(sites, prob.n_up, prob.n_dn, _lrfep_cloud_ground_loop_count(prob.config))
end

function _lrfep_cloud_fits(n_sites, n_up, n_dn, P)
    states = _lrfep_cloud_transfer_size(n_sites, n_up, n_dn)
    states === nothing && return false
    # The rooted-loop sampler stores a dense matrix for every power.
    return P <= _CLOUD_BYTES ÷ (sizeof(Float64) * states^2) - 12
end


function _cloud_size(mol, level)
    sites = length(mol.atoms) * _lrfep_cloud_sites_per_atom(level)
    states = _lrfep_cloud_transfer_size(sites, mol.n_up, mol.n_dn)
    isnothing(states) && throw(ArgumentError(
        "the spin sector exceeds the real-space dense cloud budget; use strategy=:orbital"))
    return (; sites, states)
end

function _cloud_schedule(system, config, beta)
    (; sites, states) = _cloud_size(system, config.level)
    preferred_dt = (10 / 9) / max(1.0, maximum(effective_Z, system.atoms))
    limit = max(1, _CLOUD_BYTES ÷ (sizeof(Float64) * states^2) - 14)
    if iszero(config.temperature)
        P = min(_lrfep_cloud_ground_loop_count(config), limit)
        dt = preferred_dt
    else
        # Bound the ratio before conversion to Int, even at very low T.
        P = round(Int, clamp(beta / preferred_dt, 1, min(config.P, limit)))
        dt = beta / P
    end
    _lrfep_cloud_fits(sites, system.n_up, system.n_dn, P) ||
        throw(ArgumentError("cloud transfer exceeds the dense memory budget"))
    return P, _lrfep_positive(dt, "cloud time step")
end
