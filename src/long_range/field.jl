function _lrfep_lr_nuclear(X, atoms, rc)
    potential = 0.0
    for x in eachcol(X), at in atoms
        r = hypot(x[1] - at.center[1], x[2] - at.center[2], x[3] - at.center[3])
        potential -= effective_Z(at) * _lrfep_lr(r, rc)
    end
    return potential
end

function _lrfep_field_statistics(nys::PaddedErfNystrom, X)
    field = zeros(size(nys.pivots, 2))
    self = 0.0
    for x in eachcol(X)
        features = eval_nystrom_features(nys, x)
        field .+= features
        self += sum(abs2, features)
    end
    return field, self
end

"""Draw the complex Gaussian long-range factor."""
function sample_lr_aux_field_factor(nys::PaddedErfNystrom, X, mol, dt, rng::AbstractRNG)
    atoms = _lrfep_scalar_atoms(mol)
    x = _lrfep_check_coordinates(_lrfep_coordinates(X))
    t = Float64(dt)
    isfinite(t) && t >= 0 || throw(ArgumentError("dt must be finite and nonnegative"))
    nuclear = _lrfep_lr_nuclear(x, atoms, nys.r_c)
    field, self = _lrfep_field_statistics(nys, x)
    phase = sqrt(t) * dot(randn(rng, length(field)), field)
    return exp(-t * (nuclear - self / 2)) * cis(phase)
end
