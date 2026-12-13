# OpathRealSpace.jl

[![CI](https://github.com/GDufenshuoo/OpathRealSpace.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/GDufenshuoo/OpathRealSpace.jl/actions/workflows/ci.yml)
[![Julia 1.10+](https://img.shields.io/badge/Julia-1.10%2B-9558B2)](https://julialang.org/downloads/)
[![Documentation](https://img.shields.io/badge/docs-online-2563eb)](https://blog.zilongwang.site/Opath-docs/realspace/en/)

OpathRealSpace compares orbital and projected Gaussian cloud descriptions of the
same molecule. It extends the [OpathFrontend.jl](https://github.com/GDufenshuoo/OpathFrontend.jl)
driver with real-space spectra, Coulomb bridges, transfer matrices and force estimators.

[API reference](https://blog.zilongwang.site/Opath-docs/realspace/en/reference/api/) · [Examples](examples/) · [Contributing](CONTRIBUTING.md)

## Installation

Use Julia 1.10 or later in the 1.x series. Install the unregistered packages together so Julia can resolve their dependencies.
Run the following in a Julia REPL with your project environment active.

```julia
using Pkg
Pkg.add([
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/Opath.jl.git"),
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/OpathFrontend.jl.git"),
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/OpathRealSpace.jl.git"),
])
```

## Quick start

Compute both energies for H₂ at 1.4 bohr in one call.

```julia
using Opath, OpathFrontend, OpathRealSpace

mol = molecule_h2(1.4)
problem = LRFEPProblem(mol; level=0, rep=:both)
result = opath_solve(problem)
(; orbital, realspace, energy_difference) = result.solution.details
@show orbital.energy realspace.energy energy_difference
@assert energy_difference ≈ orbital.energy - realspace.energy
@assert isapprox(realspace.energy, -1.151816790; atol=2e-8)
```

Expect about −1.061224 Ha in the orbital space and −1.151817 Ha in the cloud space.
Their difference is orbital minus cloud energy. The spaces contain 4 and 196 determinants,
respectively, so this difference alone cannot measure the error of either model.

## Examples

- [Spectrum](examples/spectrum.jl) and [thermal trace](examples/thermal.jl) compare finite-space observables.
- [Coulomb bridges](examples/bridges.jl) and [forces](examples/forces.jl) illustrate lower-level estimators.

Use `rep=:realspace` for small sectors with bare nuclei or local effective core potentials.
Nonlocal projectors require `:orbital`. At positive temperature the cloud model adds
harmonic confinement with frequency 0.5.

## Development

Clone the repositories you need into a common parent directory. Reuse any existing checkouts.

```sh
git clone https://github.com/GDufenshuoo/Opath.jl.git
git clone https://github.com/GDufenshuoo/OpathFrontend.jl.git
git clone https://github.com/GDufenshuoo/OpathRealSpace.jl.git
cd OpathRealSpace.jl
julia --project=. scripts/setup.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for fast tests and the documentation build.

## Citation and license

If you use OpathRealSpace.jl in your research, please [cite the software](CITATION.cff).

Copyright © 2026 Zilong Wang. Released under the [MIT License](LICENSE).
