function _lrfep_cloud_partition(K::Diagonal, P, config; require_positive=true)
    # A scalar normalization keeps the sampler's returned partition in
    # range. Its logarithm is restored before taking temperature differences.
    scale = maximum(abs, K.diag)
    isfinite(scale) && scale > 0 ||
        throw(ArgumentError("the real-space cloud has no finite nonzero transfer"))
    sampled = run_lrfep_cloud_loop_sampler(K ./ scale, P; n_samples=config.n_paths, config.seed)
    positive = isfinite(sampled.Z_est) && sampled.Z_est > 0
    (positive || !require_positive) ||
        throw(ArgumentError("the real-space cloud sampled a nonpositive partition; increase the path budget"))
    return (; logZ=positive ? log(sampled.Z_est) + P * log(scale) : nothing,
        logZ_se=positive ? sampled.Z_se / sampled.Z_est : nothing, sampled, scale)
end
