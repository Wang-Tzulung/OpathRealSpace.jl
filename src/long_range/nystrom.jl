"""Long-range Coulomb features with a lower-triangular Gram factor."""
struct PaddedErfNystrom
    pivots::Matrix{Float64}
    r_c::Float64
    C_c::Float64
    L_chol::LowerTriangular{Float64,Matrix{Float64}}
    reg_shift::Float64
    gram_residual::Float64
    padded_radius::Float64
    padded_order::Int
end

PaddedErfNystrom(pivots, r_c, C_c, L_chol) =
    PaddedErfNystrom(pivots, r_c, C_c, L_chol, 0.0, Inf, 0.0, 0)

const _LRFEP_MAX_GRAM_BYTES = 256 * 1024^2

function _lrfep_gram_rank_limit(max_gram_bytes)
    max_gram_bytes >= 0 || throw(ArgumentError("max_gram_bytes must be nonnegative"))
    return isqrt(Int128(max_gram_bytes) ÷ sizeof(Float64))
end

function _lrfep_gram_capacity_error(rank, max_gram_bytes)
    # The diagnostic can represent arbitrarily large rejected lattices.
    gib = sizeof(Float64) * BigFloat(rank)^2 / 1024^3
    throw(ArgumentError("Nyström Gram at rank $rank requires $(round(gib; sigdigits=5)) GiB (max_gram_bytes=$max_gram_bytes)"))
end

"""
    build_erf_nystrom(pivots; r_c=1.0, max_gram_bytes=256*1024^2)

Build Nyström features from distinct three-dimensional pivot columns. The
budget applies to the dense Float64 Gram buffer, factored in place.
"""
function build_erf_nystrom(pivots::AbstractMatrix{<:Real}; r_c::Real=1.0,
    max_gram_bytes::Int=_LRFEP_MAX_GRAM_BYTES)
    rank = size(pivots, 2)
    rank > 0 || throw(ArgumentError("at least one pivot is required"))
    rank <= _lrfep_gram_rank_limit(max_gram_bytes) || _lrfep_gram_capacity_error(rank, max_gram_bytes)
    points = _lrfep_check_coordinates(Matrix{Float64}(pivots))
    return _lrfep_factor_erf_gram(points, _lrfep_positive(r_c, "r_c"), 0.0, 0)
end

function _lrfep_fill_erf_gram!(gram, points, rc, shift)
    rank = size(points, 2)
    for j in 1:rank
        gram[j, j] = _lrfep_lr(0.0, rc) + shift
        for i in (j + 1):rank
            distance = hypot(points[1, i] - points[1, j], points[2, i] - points[2, j],
                points[3, i] - points[3, j])
            gram[i, j] = _lrfep_lr(distance, rc)
        end
    end
    return Hermitian(gram, :L)
end

_lrfep_kernel_roundoff(center) = 64eps(center)

function _lrfep_gram_roundoff(rank, center, shift)
    # Bound each off-diagonal entry of the Cholesky backward error by the
    # diagonal row norms, then include the kernel and diagonal evaluations.
    diagonal = center + shift
    return _lrfep_kernel_roundoff(center) + 8 * (rank + 2) * eps(diagonal)
end

function _lrfep_factor_erf_gram(points, rc, padded_radius, padded_order)
    rank = size(points, 2)
    length(Set(Tuple(p) for p in eachcol(points))) == rank ||
        throw(ArgumentError("Nyström pivots must be distinct"))
    center = _lrfep_lr(0.0, rc)
    isfinite(center) && center > 0 || throw(ArgumentError("Nyström kernel scale must be positive and finite"))
    gram = Matrix{Float64}(undef, rank, rank)
    # For padded lattices ensure L*L' dominates the true Gram despite the
    # entrywise backward error. The positive margin also bounds triangular solves.
    shift = padded_order == 0 ? 0.0 : 2 * rank * _lrfep_gram_roundoff(rank, center, 0.0)
    factor = cholesky!(_lrfep_fill_erf_gram!(gram, points, rc, shift); check=false)
    if padded_order == 0 && (!issuccess(factor) || minimum(abs2, diag(factor.L)) <= 4 * rank * eps(center))
        shift = 4 * rank * eps(center)
        factor = cholesky!(_lrfep_fill_erf_gram!(gram, points, rc, shift))
    end
    issuccess(factor) || throw(ArgumentError("Nyström Gram factorization failed after diagonal regularization"))
    residual = shift + _lrfep_gram_roundoff(rank, center, shift)
    return PaddedErfNystrom(points, rc, center, factor.L, shift, residual, padded_radius, padded_order)
end

"""
    build_padded_erf_nystrom(b, p; r_c=1.0, max_gram_bytes=256*1024^2)

Build the padded cubic lattice. The Gram
budget is checked before allocating either the lattice or its Gram buffer.
"""
function build_padded_erf_nystrom(b::Real, p::Int; r_c::Real=1.0,
    max_gram_bytes::Int=_LRFEP_MAX_GRAM_BYTES)
    radius = _lrfep_positive(b, "b")
    p >= 2 || throw(ArgumentError("p must be at least two"))
    rc = _lrfep_positive(r_c, "r_c")
    max_rank = _lrfep_gram_rank_limit(max_gram_bytes)
    spacing = rc / (16 * sqrt(2.0 * p))
    extent_float = max(1.0, ceil(radius / spacing))
    if extent_float > max_rank || p > max_rank
        extent_big = isfinite(extent_float) ? BigInt(extent_float) :
            ceil(BigInt, BigFloat(radius) * (16 * sqrt(2 * BigFloat(p))) / rc)
        _lrfep_gram_capacity_error((2 * extent_big + p)^3, max_gram_bytes)
    end
    extent = Int(extent_float)
    side = 2 * Int128(extent) + p
    rank = side^3
    rank <= max_rank || _lrfep_gram_capacity_error(rank, max_gram_bytes)
    lattice = -extent:(extent + p - 1)
    points = Matrix{Float64}(undef, 3, Int(rank))
    column = 0
    for k in lattice, j in lattice, i in lattice
        column += 1
        points[1, column] = spacing * i
        points[2, column] = spacing * j
        points[3, column] = spacing * k
    end
    return _lrfep_factor_erf_gram(points, rc, radius, p)
end

"""
    nystrom_kernel_error_bound(nys, b, p)

Conservative absolute pair-kernel error bound for Float64 probe coordinates
in `[-b,b]^3` on the padded lattice built with order `p`. Includes diagonal
regularization, Gram backward error, and feature-solve and dot-product
roundoff under standard floating-point arithmetic without overflow or
underflow. `gram_residual` bounds the maximum entrywise Gram error.
"""
function nystrom_kernel_error_bound(nys::PaddedErfNystrom, b::Real, p::Int)
    radius = _lrfep_positive(b, "b")
    p == nys.padded_order && 0 < radius <= nys.padded_radius ||
        throw(ArgumentError("the bound requires the matching padded Nyström lattice and a contained probe box"))
    rank = size(nys.pivots, 2)
    center = nys.C_c
    kernel_error = _lrfep_kernel_roundoff(center)
    exact_center = center + kernel_error
    gram_error = _lrfep_gram_roundoff(rank, center, nys.reg_shift)
    eigenvalue_floor = nys.reg_shift - rank * gram_error
    eigenvalue_floor > 0 || return Inf

    # K/C is an integral of Gaussian kernels. Its feature map has coordinate
    # fourth-derivative norm at most sqrt(1680*C)/r_c^4. Cubic interpolation
    # in one cell has remainder <= h^4/16 times this norm and coefficient
    # one-norm <= 2. Tensor interpolation gives a factor 1+2+4 and one-norm <= 8.
    relative_spacing = inv(16 * sqrt(2.0 * p))
    grid_size = maximum(abs, nys.pivots)
    grid_roundoff = 64 * sqrt(6 * exact_center) * (eps(grid_size) / nys.r_c)
    interpolation = (7 / 16) * sqrt(1680 * exact_center) * relative_spacing^4 + grid_roundoff
    # The Schur complement is PSD. Test its diagonal variational formula
    # with those interpolation coefficients, then use Cauchy–Schwarz.
    projection_error = interpolation^2 + 64 * nys.gram_residual

    # A backward-stable triangular solve perturbs L by at most gamma |L|.
    # The Cholesky margin and Frobenius norm control the resulting feature error.
    gamma = 4 * (rank + 1) * eps(Float64)
    factor_norm = sqrt(rank * (center + nys.reg_shift + gram_error))
    root_floor = sqrt(eigenvalue_floor)
    eta = gamma * (factor_norm / root_floor)
    eta < 1 || return Inf
    feature_norm = sqrt(exact_center)
    feature_error = (sqrt(rank) * kernel_error / root_floor + eta * feature_norm) / (1 - eta)
    dot_error = gamma * (feature_norm + feature_error)^2
    solve_error = feature_error * (2 * feature_norm + feature_error)
    return (9 * 16.0^(-p)) * center + projection_error + solve_error + dot_error + kernel_error
end

"""
    eval_nystrom_features(nys::PaddedErfNystrom, x) -> Vector{Float64}

Evaluate the orthonormalized long-range Nystrom feature vector at 3D point `x`.
"""
function eval_nystrom_features(nys::PaddedErfNystrom, x)
    length(x) == 3 || throw(DimensionMismatch("x must contain three coordinates"))
    all(isfinite, x) || throw(ArgumentError("x must contain finite coordinates"))
    kernel = [_lrfep_lr(hypot(p[1] - x[1], p[2] - x[2], p[3] - x[3]), nys.r_c)
              for p in eachcol(nys.pivots)]
    return nys.L_chol \ kernel
end

"""
    eval_nystrom_pair(nys::PaddedErfNystrom, x, y) -> Float64

Evaluate the Nystrom-approximated long-range Coulomb interaction `v_coulomb_lr(|x - y|)`
as the inner product of feature vectors at `x` and `y`.
"""
eval_nystrom_pair(nys::PaddedErfNystrom, x, y) =
    dot(eval_nystrom_features(nys, x), eval_nystrom_features(nys, y))
