# Real-space calculations {#realspace-1}

An H₂ molecule at 1.4 bohr has four determinants in the minimal orbital calculation and 196 in the first Gaussian cloud. What changes when we let the two electrons occupy the larger space?

Start with [the same molecule in two representations](getting_started/). Then examine [the Gaussian basis and thermal trace](guide/cloud/), [the short-range bridge and signed transfer](guide/bridges/) or [force estimators](guide/forces/).

## Which quantity do I need? {#realspace-2}

| Quantity | Entry point | Result |
|:--|:--|:--|
| Projected energy levels | `cloud_spectrum(mol)` | `energies` in Ha including nuclear repulsion |
| Ground or thermal energy | `lrfep_solve(problem)` | `LRFEPSolution` |
| Difference between representations | `opath_solve(problem; strategy=:both)` | `solution.details.energy_difference` |
| Trace of a supplied transfer | `run_lrfep_cloud_loop_sampler(K, P)` | `Z_est` and `Z_exact` |

See [numerical checks](reference/validation/) for basis sensitivity and [API](reference/api/) for arguments and return values.
