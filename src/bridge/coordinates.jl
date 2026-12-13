_lrfep_coordinates(X::AbstractMatrix{<:Real}) = X
_lrfep_coordinates(X::AbstractVector{<:Real}) = reshape(X, 3, :)
_lrfep_atoms(mol::MolecularSystem) = mol.atoms
_lrfep_atoms(::Nothing) = ()

function _lrfep_scalar_atoms(mol)
    atoms = _lrfep_atoms(mol)
    any(at -> at.nonlocal_ecp !== nothing, atoms) &&
        throw(ArgumentError("nonlocal angular-projector ECPs require the orbital BECKE/ISDF LRFEP solver with nonlocal shell dressing"))
    return atoms
end

function _lrfep_check_coordinates(X)
    size(X, 1) == 3 || throw(DimensionMismatch("coordinates must have three rows"))
    all(isfinite, X) || throw(ArgumentError("coordinates must be finite"))
    return X
end
