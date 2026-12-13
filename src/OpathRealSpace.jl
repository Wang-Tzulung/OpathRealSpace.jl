"""Projected molecular Gaussian spectra, Coulomb bridges and force estimators."""
module OpathRealSpace

using LinearAlgebra, Random, Statistics

include("integration/dependencies.jl")

include("bridge/coordinates.jl")
include("bridge/stopped_poisson.jl")
include("bridge/coulomb.jl")
include("bridge/surrogate.jl")
include("bridge/sampling.jl")

include("long_range/nystrom.jl")
include("long_range/field.jl")

include("transfer/sectors.jl")
include("transfer/links.jl")
include("transfer/components.jl")
include("transfer/powers.jl")
include("transfer/loops.jl")

include("forces/collar.jl")
include("forces/material.jl")
include("forces/bridge.jl")
include("forces/moments.jl")
include("forces/fragments.jl")

include("cloud/basis.jl")
include("cloud/integrals.jl")
include("cloud/determinants.jl")
include("cloud/spectrum.jl")

include("transfer/cubature.jl")

include("integration/budget.jl")
include("integration/partition.jl")
include("integration/driver.jl")

export cloud_spectrum
export stopped_poisson_loss_step, v_coulomb_sr, v_coulomb_lr
export eval_sr_bridge_surrogate, sample_sr_bridge_unbiased
export PaddedErfNystrom, build_erf_nystrom, build_padded_erf_nystrom
export eval_nystrom_features, eval_nystrom_pair, sample_lr_aux_field_factor
export build_lrfep_cloud_transfer, run_lrfep_cloud_loop_sampler
export rigid_collar_warp, sample_sr_bridge_force_unbiased
export estimate_fragment_normalized_force, canonical_fragment_force_mixture

end
