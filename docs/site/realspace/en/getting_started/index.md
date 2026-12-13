# H₂ in two representations {#getting_started-1}

## Set up the calculation {#getting_started-2}

Place Opath.jl, OpathFrontend.jl and OpathRealSpace.jl in adjacent directories. Use Julia 1.10 or later in the 1.x series. The setup script checks the identity of both dependencies and records their local paths in the manifest.

<<< ../../../../shared/realspace/setup.sh

## Hold the geometry and spin fixed {#getting_started-3}

Set the separation to 1.4 bohr and put one electron in each spin sector. The frontend constructs the molecule and defines `LRFEPProblem`. Loading the real-space package adds the molecular cloud solver. The three packages share the root `opath_solve` function.

<<< ../../../../shared/realspace/h2.jl

At level 0 the orbital estimate is −1.061224379 Ha. The Gaussian projection gives −1.151816790 Ha. The difference is defined as orbital minus real-space, or +0.090592411 Ha. Both totals include the same nuclear term. They use different finite bases. [Compare the energy levels](../guide/cloud/) before attributing this difference to the solver.

## Choose a representation {#getting_started-4}

- `:orbital` uses the orbital model. `:realspace` accepts bare nuclei and local ECPs.
- `:both` retains both results in `solution.details`. The primary energy comes from the orbital result except for a local ECP at zero temperature.
- With `rep=:auto` a local ECP at zero temperature can select real space if the sector fits. Positive temperatures, bare nuclei, nonlocal ECPs and ISDF-only inputs default to orbitals.

Pass `strategy` to `opath_solve(problem)` to override the problem's choice. The molecular engine takes a solver `tier` instead.
