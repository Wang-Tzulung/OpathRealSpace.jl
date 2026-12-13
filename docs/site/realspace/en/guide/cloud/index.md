# Gaussian clouds and thermal traces {#guide-cloud-1}

## Projection onto a finite basis {#guide-cloud-2}

At level 0 each atom contributes a central function and six displaced Gaussians along the Cartesian axes. Level 1 adds two outer functions along a bond axis. Level 2 and higher add another six off-axis functions. The displaced functions extend the space available to the electrons.

<CloudFigure />

Diagonalize the overlap matrix $S$. Keep eigenvectors with eigenvalues above $10^{-10}\lambda_{\max}(S)$ and scale each by the inverse square root of its eigenvalue. The resulting matrix $X$ satisfies $X^\mathsf{T}SX=I$. Transform the core and four-center Coulomb integrals to this basis. With $k$ independent functions, the determinant count is

$$
D=\binom{k}{N_\uparrow}\binom{k}{N_\downarrow}.
$$

The [spectrum example](../../reference/validation/) reports this count. For $m$ cloud functions, the dense two-electron tensor takes $O(m^4)$ storage. The sector matrix uses $O(D^2)$ storage and dense diagonalization takes $O(D^3)$ work. The one-electron case skips the two-electron tensor.

## Thermal trace {#guide-cloud-3}

At positive temperature the molecular driver adds $\omega^2 r^2/2$ with $\omega=0.5$. Match that potential in both calculations below. For $\beta=1/T$ and total energies $E_i$,

$$
Z=\sum_i e^{-\beta E_i},\quad U=\frac{\sum_i E_i e^{-\beta E_i}}{Z},\quad F=-T\log Z.
$$

<<< ../../../../../shared/realspace/thermal.jl

The direct sum gives $U=0.292236577$ Ha at $T=0.5$ Ha. The driver differentiates $\log Z$ with a symmetric step $10^{-3}\beta$ and returns $0.292236946$ Ha. Its transfer is diagonal and positive, so every sampled phase equals one. Zero sampling error still leaves finite-difference and projection errors. The [node transfer](../bridges/) uses a different matrix.
