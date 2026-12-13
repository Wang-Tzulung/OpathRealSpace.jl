# Displacements and force estimators {#guide-forces-1}

## Transport the coordinates {#guide-forces-2}

When one nucleus moves, transport nearby electron coordinates with it. The velocity field equals the nuclear velocity inside `r_in` and vanishes beyond `r_out`. Between them a quintic polynomial matches two derivatives at both ends. The trace of its Jacobian gives the divergence.

<<< ../../../../../shared/realspace/forces.jl

## Interpret a derivative {#guide-forces-3}

Here the interaction action is zero and each denominator weight is one. The mean of $(2,4,6)$ is 4. Increasing every sample by the same displacement gives a ratio derivative of 1. In a coupled calculation the weights and interaction action may also depend on displacement.

`sample_sr_bridge_force_unbiased` returns a bridge factor and its directional derivative. Check the time-step constraint in the [API](../../reference/api/) and keep other bare charged nuclei outside the collar. A complete molecular force requires all energy contributions and the sign convention $-\nabla E$. Neither the bridge derivative nor the ratio derivative alone supplies that force.
