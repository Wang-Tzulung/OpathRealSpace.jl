# Maintaining OpathRealSpace

## Package boundaries

| Directory under `src` | Responsibility |
|:--|:--|
| `integration` | Dependency hooks, dense budget, time steps, partition normalization and molecular driver |
| `cloud` | Contracted Gaussian basis, one- and two-electron integrals, overlap filtering and determinant spectrum |
| `bridge` | Coulomb split, Brownian bridge estimates and stopped Poisson sampling |
| `long_range` | Nyström interpolation and auxiliary fields |
| `transfer` | Node cubature, permutation links, matrix powers and rooted loops |
| `forces` | Coordinate transport, material derivatives and fragment normalization |

The molecular solver uses the diagonal transfer of the projected spectrum.
The node-based transfer accepts separate quadrature data. Keep their tests distinct.
Internal hooks in Opath.Core and OpathFrontend are version-sensitive. CI checks out
the two tested commits. Update both pins when changing the integration boundary.

## Reproduce checks

After setup, run from the repository root.

```sh
export JULIA_LOAD_PATH='@:@stdlib' JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
OPATH_REALSPACE_TEST_PROFILE=fast julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. scripts/check_examples.jl
```

The fast profile includes both representations, the three packages and spectral checks.
The full suite adds bridge, force, numerical range and file exchange tests.
Compare thermal traces at matched confinement and spin. Use strict SCF for numerical
orbital references.

## Bilingual documentation

Use Node 22 or 24. Julia generates the API include from public docstrings and
copies runnable examples for inclusion in both translations.

```sh
julia --startup-file=no --project=. docs/make.jl
npm --prefix docs ci
npm --prefix docs run build
python3 scripts/check_site.py
```

For the unified site, copy `docs/site/realspace/` and `docs/shared/realspace/`
into the corresponding directories under its VitePress project. Copy
`docs/site/.vitepress/theme/CloudFigure.vue` into the unified theme. Keep the
unified navigation, language switch, search and API filter in that project.
When adding a chapter, update its chapter catalog and both translations.
Run `npm run build` there and pass the resulting `site/.vitepress/dist` directory
as the argument to `scripts/check_site.py`. Preserve existing URLs and inventories.
Publish only the validated static output.
