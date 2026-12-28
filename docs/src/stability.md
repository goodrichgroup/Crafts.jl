# Stability

```@meta
CurrentModule = Crafts
```

Close to equilibrium, the rate equations of [Kinetics](kinetics.md) can be linearized.
Writing ``\delta\rho = \rho - \rho^\mathrm{eq}`` for the deviation from the equilibrium densities, the linearized equations read

```math
\frac{d \, \delta\rho}{dt} = S \, \delta\rho ,
```

where the stability matrix ``S`` is the derivative of the right-hand side of the rate equations with respect to the densities, evaluated at equilibrium.
Its eigenvectors are the modes through which the system relaxes, and the negatives of its eigenvalues are the corresponding relaxation rates.
Every function on this page requires the reaction network to be in detailed balance, and throws an error otherwise.

## The stability matrix

[`stabilitymatrix`](@ref) computes ``S`` at the equilibrium given by ``\xi``.

```jldoctest stab
julia> using Crafts, Roly, LinearAlgebra

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> asys = AssemblySystem(rules, EntropyModel(TreeLike(); embed3d=true));

julia> net = ReactionNetwork(asys);

julia> ξ = topotentials(asys, fill(0.1, 3), fill(8.0, 2));

julia> S = stabilitymatrix(net, ξ);

julia> size(S)
(6, 6)
```

The matrix can be expressed in two bases.
[`DensityBasis`](@ref), the default, uses the densities themselves, in which ``S`` is in general not symmetric.
[`SymmetricBasis`](@ref) rescales the densities by the square roots of their equilibrium values, ``\delta\rho \to D^{-1} \delta\rho`` with ``D = \mathrm{diag}(\sqrt{\rho^\mathrm{eq}})``.
In this basis ``S`` is symmetric, so its eigenvalues are real and its eigenvectors orthogonal.

```jldoctest stab
julia> Ssym = Symmetric(stabilitymatrix(net, ξ, SymmetricBasis()));

julia> issymmetric(Ssym)
true
```

The two matrices are related by the similarity transform ``D``, so they have the same eigenvalues, and an eigenvector ``v`` of the symmetric form corresponds to the eigenvector ``D v`` in the density basis.
The symmetric basis is therefore the better choice for computing the modes.

Each species contributes one conserved quantity, its total particle density, and each conserved quantity contributes a zero eigenvalue.
The remaining eigenvalues are negative.

```jldoctest stab
julia> count(<(-1e-8), eigvals(Ssym)) == nstructures(asys) - nspecies(asys)
true
```

The in-place variants [`stabilitymatrix!`](@ref) and [`stabilityjacobian!`](@ref) write into a preallocated array, and the keyword `scale` multiplies the result by a constant.

## Correlation time

The slowest relaxation rate sets the time the system takes to equilibrate.
[`correlationtime`](@ref) returns its inverse, the correlation time.

```jldoctest stab
julia> round(correlationtime(net, ξ); digits=4)
9.4087
```

By default it discards one zero eigenvalue per species, and the keyword `nconserved` changes that number.
`correlationtime` can also be applied to a matrix directly.
A symmetric matrix should then be wrapped in `Symmetric`, which is faster and more accurate.
An equilibrium without decaying modes has an infinite correlation time.

## Derivatives

[`stabilityjacobian`](@ref) returns the derivative of the stability matrix with respect to the entries of ``\xi``, as an array with one matrix slice per parameter.

```jldoctest stab
julia> size(stabilityjacobian(net, ξ))
(6, 6, 5)
```
