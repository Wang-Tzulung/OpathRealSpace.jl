# Becke quadrature for node transfers, distinct from the Gaussian basis.
function _lrfep_molecular_cloud(mol, level)
    centers = [at.center for at in mol.atoms]
    # Becke-partitioned Gaussian cubature. A center and a shell match the
    # zeroth, second and fourth radial moments of the Gaussian envelope.
    dirs, angular = if level == 1
        (hcat(([x, y, z] ./ sqrt(3) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1))...),
            fill(1 / 8, 8))
    else
        lebedev_grid(level == 0 ? 6 : 14)
    end
    sites = Dict{NTuple{3,Float64},Int}()
    points = NTuple{3,Float64}[]
    weights = Float64[]
    function add_site!(point, weight)
        iszero(weight) && return
        index = get(sites, point, 0)
        if index == 0
            push!(points, point)
            push!(weights, weight)
            sites[point] = length(points)
        else
            weights[index] += weight
        end
    end
    for (i, atom) in enumerate(mol.atoms)
        variance = inv(3 * max(1.0, effective_Z(atom)))
        radius = sqrt(5 * variance)
        volume = (2pi * variance)^1.5
        add_site!(atom.center, (2 / 5) * volume)
        shell_weight = (3 / 5) * volume * exp(2.5)
        for (direction, angular_weight) in zip(eachcol(dirs), angular)
            point = ntuple(k -> atom.center[k] + radius * direction[k], 3)
            partition = _becke_partition_weights(centers, point)
            add_site!(point, shell_weight * angular_weight * partition[i])
        end
    end
    return hcat(collect.(points)...), weights
end
