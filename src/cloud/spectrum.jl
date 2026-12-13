function _cloud_orthogonal_basis(bfs, mol, box_omega)
    nb = length(bfs)
    S = zeros(nb, nb)
    H1 = zeros(nb, nb)
    @inbounds for j in 1:nb, i in 1:j
        sij = 0.0
        hij = 0.0
        for pa in bfs[i], pb in bfs[j]
            ds, dh = _cloud_prim_1e(pa, pb, mol, box_omega)
            sij += ds
            hij += dh
        end
        S[i, j] = S[j, i] = sij
        H1[i, j] = H1[j, i] = hij
    end

    egS = eigen(Symmetric(S))
    s_thresh = 1.0e-10 * maximum(egS.values)
    keep = findall(>(s_thresh), egS.values)
    isempty(keep) && throw(ArgumentError("real-space Gaussian cloud overlap is numerically singular"))
    X = egS.vectors[:, keep] * Diagonal(1.0 ./ sqrt.(egS.values[keep]))
    return X, Symmetric(transpose(X) * H1 * X)
end

function _lrfep_gaussian_cloud_spectrum(
    mol::MolecularSystem,
    n_up::Int,
    n_dn::Int,
    level::Int;
    box_omega::Float64=0.0
)
    atoms = _lrfep_scalar_atoms(mol)
    isempty(atoms) && throw(ArgumentError("molecular cloud requires at least one atom"))
    built = _build_molecular_gaussian_cloud(mol, level)
    bfs = built.bfs
    nb = length(bfs)
    X, h = _cloud_orthogonal_basis(bfs, mol, box_omega)
    k = size(X, 2)
    k >= max(n_up, n_dn) || throw(ArgumentError("too few independent cloud orbitals"))
    H = if n_up + n_dn == 1
        h
    else
        eri = _cloud_rotate_eri(_cloud_repulsion(bfs), X)
        _cloud_sector_matrix(h, eri, n_up, n_dn)
    end
    evals = eigvals(H)
    return (n_sites=nb, k_orbs=k, n_states=length(evals), nodes=built.nodes, evals=evals)
end

"""
    cloud_spectrum(mol::MolecularSystem; level=0, box_omega=0.0)

Return the sorted fixed-spin `energies` (Ha, including nuclear repulsion),
`n_sites`, `k_orbs` after overlap filtering, and `n_states` of the projected
Gaussian Hamiltonian. Use `box_omega=0.5` to match the thermal driver.
Supports bare nuclei and local ECPs within the dense sector budget.
"""
function cloud_spectrum(mol::MolecularSystem; level::Int=0, box_omega::Real=0.0)
    level >= 0 || throw(ArgumentError("level must be nonnegative"))
    omega = Float64(box_omega)
    isfinite(omega) && omega >= 0 || throw(ArgumentError("invalid box_omega"))
    _cloud_size(mol, level)
    spec = _lrfep_gaussian_cloud_spectrum(mol, mol.n_up, mol.n_dn, level; box_omega=omega)
    return (; energies=spec.evals .+ mol.E_nuc, spec.n_sites, spec.k_orbs, spec.n_states)
end
