function _lrfep_draw_index(rng, weights)
    target = rand(rng) * sum(weights)
    last_positive = 0
    for i in eachindex(weights)
        weights[i] > 0 || continue
        target -= weights[i]
        target < 0 && return i
        last_positive = i
    end
    last_positive > 0 || error("rooted loop has no positive continuation")
    return last_positive
end

function _lrfep_cloud_components(K)
    sites = axes(K, 1)
    if istriu(K) || istril(K)
        return [[i] for i in sites if !iszero(K[i, i])]
    end
    # Kosaraju's two passes follow the transfer and then its transpose.
    labels = zeros(Int, length(sites))
    order = Int[]
    function visit!(i)
        labels[i] = -1
        for j in sites
            iszero(labels[j]) && !iszero(K[i, j]) && visit!(j)
        end
        push!(order, i)
    end
    function assign!(i, label)
        labels[i] = label
        for j in sites
            labels[j] == -1 && !iszero(K[j, i]) && assign!(j, label)
        end
    end
    for i in sites
        iszero(labels[i]) && visit!(i)
    end
    for i in Iterators.reverse(order)
        labels[i] == -1 && assign!(i, i)
    end
    blocks = [Int[] for _ in sites]
    for i in sites
        push!(blocks[labels[i]], i)
    end
    return filter(blocks) do block
        length(block) > 1 || (!isempty(block) && !iszero(K[only(block), only(block)]))
    end
end
