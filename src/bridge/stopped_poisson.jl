"""
    stopped_poisson_loss_step(loss_fn, mark_fn, X0, t, kappa, vartheta, c_cap, rng;
                              drift_dt=t/8, diff_coeff=0.5, loss_bound=nothing)

Draw a three-dimensional Brownian skeleton and stopped Poisson loss weight.
`loss_fn(X)` gives the nonnegative mean loss and `mark_fn(X, rng)` supplies an
independent nonnegative mark. The conditional identity
holds when the mark mean equals the loss and the mark is bounded by `kappa*loss`.

By default the base and clock use the left-end loss on intervals of length at
most `drift_dt`. With a finite global `loss_bound` the residual clock is thinned
at exact Brownian candidate locations and the base is represented by independent
zero/one Poisson survival marks, giving the continuous-path mean. The returned
`n_marks` counts only evaluated residual marks. On killing, `X_end` is the last
visited position.
"""
function stopped_poisson_loss_step(
    loss_fn, mark_fn, X0, t::Real, kappa::Real, vartheta::Real, c_cap::Real, rng::AbstractRNG;
    drift_dt::Real=t/8, diff_coeff::Real=0.5, loss_bound::Union{Nothing,Real}=nothing
)
    duration = Float64(t)
    isfinite(duration) && duration >= 0 || throw(ArgumentError("t must be finite and nonnegative"))
    k = Float64(kappa)
    v = Float64(vartheta)
    cap = Float64(c_cap)
    diffusion = Float64(diff_coeff)
    isfinite(k) && k >= 1 || throw(ArgumentError("kappa must be finite and >= 1"))
    0 < v <= 1 || throw(ArgumentError("vartheta must lie in (0, 1]"))
    isfinite(cap) && cap >= 0 || throw(ArgumentError("c_cap must be finite and nonnegative"))
    isfinite(diffusion) && diffusion >= 0 || throw(ArgumentError("diff_coeff must be finite and nonnegative"))
    X = Float64.(collect(X0))
    length(X) == 3 || throw(DimensionMismatch("X0 must contain three coordinates"))
    all(isfinite, X) || throw(ArgumentError("X0 must be finite"))
    duration == 0 && return (W_c=1.0, killed=false, n_marks=0, X_end=X)
    log_weight = 0.0
    n_marks = 0

    function diffuse!(dt)
        if diffusion > 0
            X .+= sqrt(2 * diffusion * dt) .* randn(rng, size(X))
        end
    end

    function evaluate_mark(loss)
        mark = Float64(mark_fn(X, rng))
        isfinite(mark) && mark >= 0 || throw(ArgumentError("marks must be finite and nonnegative"))
        a = clamp((mark / loss) / k, 0.0, 1.0)
        n_marks += 1
        killed, log_factor = _r2_stopped_mark(rng, a, v)
        log_weight += log_factor
        return killed
    end

    if loss_bound === nothing
        spacing = _lrfep_positive(drift_dt, "drift_dt")
        n_steps = ceil(Int, duration / spacing)
        dt = duration / n_steps
        for _ in 1:n_steps
            loss = Float64(loss_fn(X))
            isfinite(loss) && loss >= 0 || throw(ArgumentError("loss must be finite and nonnegative"))
            base = min(loss, cap)
            log_weight -= base * dt
            hazard = dt * k * (loss - base)
            isfinite(hazard) || throw(ArgumentError("clock intensity over the substep must be finite"))
            while hazard > 0
                hazard -= randexp(rng)
                hazard > 0 || break
                evaluate_mark(loss) && return (W_c=0.0, killed=true, n_marks=n_marks, X_end=X)
            end
            diffuse!(dt)
        end
    else
        bound = Float64(loss_bound)
        isfinite(bound) && bound >= 0 || throw(ArgumentError("loss_bound must be finite and nonnegative"))
        envelope = min(bound, cap) + k * max(bound - cap, 0)
        isfinite(envelope) || throw(ArgumentError("clock envelope must be finite"))
        remaining = duration
        while envelope > 0
            ds = randexp(rng) / envelope
            ds < remaining || break
            diffuse!(ds)
            remaining -= ds
            loss = Float64(loss_fn(X))
            0 <= loss <= bound || throw(ArgumentError("loss must lie in [0, loss_bound]"))
            base = min(loss, cap)
            draw = rand(rng) * envelope
            draw < base && return (W_c=0.0, killed=true, n_marks=n_marks, X_end=X)
            if draw < base + k * (loss - base)
                evaluate_mark(loss) && return (W_c=0.0, killed=true, n_marks=n_marks, X_end=X)
            end
        end
        diffuse!(remaining)
    end
    return (W_c=exp(log_weight), killed=false, n_marks=n_marks, X_end=X)
end
