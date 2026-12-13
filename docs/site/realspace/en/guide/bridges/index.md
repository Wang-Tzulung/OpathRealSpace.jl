# Coulomb bridges and signed loops {#guide-bridges-1}

## Split the interaction {#guide-bridges-2}

For a positive length $r_c$, split $1/r$ into $\mathrm{erfc}(r/r_c)/r$ and $\mathrm{erf}(r/r_c)/r$. The second term tends to $2/(\sqrt{\pi}r_c)$ at the origin. The first retains the singularity. Columns of $X,Y$ contain three-dimensional electron coordinates at the two ends of a time step.

<<< ../../../../../shared/realspace/bridges.jl

The deterministic surrogate exponentiates the first cumulant. The random bridge estimates the short-range weight using an ordered expansion. Compare sample means over independent draws. A single draw need not reproduce the surrogate. The Nyström example checks the smooth pair interaction at two interpolation sites.

## Trace a transfer matrix {#guide-bridges-3}

The supplied nodes and quadrature weights define the finite transfer $K$. Each matrix element sums signed, same-spin permutation links using the deterministic surrogate. For the default permutation-resolved diagnostic, $A$ sums the magnitudes **before** cancellation. The loop sampler uses $|K|$ **after** cancellation. Their frustration diagnostics can differ.

For small matrices, compare `Z_est` with `Z_exact` and $\mathrm{tr}(K^P)$. This checks the trace of the supplied matrix. It does not measure the spatial quadrature or short-range approximation error. The example's two nodes serve only to test the matrix calculation.
