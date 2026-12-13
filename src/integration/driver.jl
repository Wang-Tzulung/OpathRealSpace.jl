function OpathFrontend._lrfep_solve_realspace(prob::LRFEPProblem{MolecularSystem})
    (; system, config, n_up, n_dn) = prob
    (n_up, n_dn) == (system.n_up, system.n_dn) ||
        throw(ArgumentError("real-space LRFEP requires the molecular system's fixed-spin sector"))
    _lrfep_has_nonlocal_ecp(system) &&
        throw(ArgumentError("real-space LRFEP supports bare nuclei and local ECPs; use strategy=:orbital for nonlocal ECPs"))
    zero_temp = iszero(config.temperature)
    beta = zero_temp ? Inf : inv(config.temperature)
    omega = _lrfep_box_omega(config)
    P, dt = _cloud_schedule(system, config, beta)
    rc = sqrt(2 * dt)

    spec = _lrfep_gaussian_cloud_spectrum(system, n_up, n_dn, config.level; box_omega=omega)
    e0_elec = first(spec.evals)
    # Keep diagonal transfer entries well within Float64 range before partition sampling.
    shift_e = abs(dt * e0_elec) > 300.0 ? e0_elec : 0.0
    function cloud_transfer(t)
        return Diagonal(exp.(clamp.(-t .* (spec.evals .- shift_e), -700.0, 300.0)))
    end
    function cloud_part(t; require_positive=true)
        raw = _lrfep_cloud_partition(cloud_transfer(t), P, config; require_positive)
        iszero(shift_e) && return raw
        return (; logZ=raw.logZ - P * t * shift_e, raw.logZ_se, raw.sampled, raw.scale)
    end

    partition = cloud_part(dt; require_positive=!zero_temp)
    nuclear = system.E_nuc
    if zero_temp
        leading = exp(-dt * (e0_elec - shift_e))
        leading > 0 || throw(ArgumentError("the real-space cloud has no positive leading eigenvalue"))
        energy = nuclear + e0_elec
        se, free_energy, logZ = 0.0, energy, nothing
        details = (; target=:molecular_ground, estimator=:cloud_transfer_ground, leading,
            exact_reference=nothing)
    else
        h = 1e-3 * beta
        lower = cloud_part((beta - h) / P)
        upper = cloud_part((beta + h) / P)
        energy = nuclear + (lower.logZ - upper.logZ) / (2h)
        se = (lower.logZ_se + upper.logZ_se) / (2h)
        logZ = partition.logZ - beta * nuclear
        free_energy = -logZ / beta
        details = (; target=:confined_molecular_thermal, estimator=:cloud_loop_sampler,
            beta_difference=h, logZ_se=partition.logZ_se, exact_reference=nothing)
    end
    interval = _lrfep_molecular_enclosure(system, omega, beta)
    details = merge(details, (; config, box_omega=omega, backend=:continuous_cloud,
        cloud_sites=spec.n_sites, cloud_states=spec.n_states, r_c=rc, dt, P,
        Phi_ex=0.0, frustration_ok=true, loop=partition,
        diagnostic_interval=_lrfep_stat_band(energy, se, config.budget.tol_total)))
    return LRFEPSolution(config.level, :realspace, config.temperature, beta, energy, free_energy,
        logZ, se, interval, 0.0, config.budget, details)
end
