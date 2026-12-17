# Entropy models

```@meta
CurrentModule = Crafts
```

The entropic partition function ``\Omega_s`` of a structure ``s`` is the configuration space integral over its internal degrees of freedom, together with its overall position and orientation, with the energy at the minimum taken out.
It accounts for the rotational and vibrational freedom of the structure, and it is the quantity that distinguishes structures of the same composition and energy.
An [`EntropyModel`](@ref) specifies how Crafts.jl computes it: a bond potential, which describes the energy of a bond as a function of the relative pose of the two particles, and an entropy solver, which approximates the integral.

## Units

Crafts.jl measures energies in units of ``k_\mathrm{B} T``, so that ``\beta = 1``, and concentrations in units of an arbitrary reference concentration ``\rho_0``, so that ``\rho_0 = 1``.
The reference concentration drops out of every physical result.
Bond energies are given as bond strengths ``\varepsilon_\tau > 0``, one per bond type ``\tau``, so that the energy of a structure at its minimum is

```math
E_s = - \sum_\tau b_s^\tau \varepsilon_\tau ,
```

where ``b_s^\tau`` is the number of bonds of type ``\tau`` in ``s``.

## The form of the partition function

For structures held together by identical, harmonic bonds, every approximation implemented here has the form

```math
\Omega_s = \frac{\rho_0 \, |\mathrm{SO}(d)|}{\sigma_s} \left[ \frac{\rho_0}{\rho_\mathrm{b}} \right]^{n_s - 1} G_s .
```

Here ``n_s`` is the number of particles in ``s``, ``\sigma_s`` its symmetry number, ``|\mathrm{SO}(d)|`` the volume of the rotation group in ``d`` dimensions (``2\pi`` in two and ``8\pi^2`` in three dimensions), and ``\rho_\mathrm{b} = \omega^{-1}`` the concentration scale set by the bond volume ``\omega``, the configuration space volume of a single bond.
The dimensionless geometry factor ``G_s`` compares ``\Omega_s`` with that of a treelike structure of the same size.
It depends only on how the particles are connected and on the shape of the bond Hessian, and the approximations differ only in how they compute it.

## Entropy solvers

| Solver | ``G_s`` | Requires | Accuracy |
|:--|:--|:--|:--|
| [`TreeLike`](@ref) | ``1`` | nothing, or a potential for ``\omega`` | Exact for trees, an upper bound otherwise. |
| [`MeanFieldCompositional`](@ref) | ``\left[ n_s / 2 b_s \right]^{d_\mathrm{t} (n_s - 1)/2}`` | nothing, or a potential for ``\omega`` | Requires only the number of particles and bonds. |
| [`MeanFieldTopological`](@ref) | ``\prod_i z_{s,i}^{-\frac{d_\mathrm{t}}{2} \left(1 - \frac{1}{n_s}\right)}`` | nothing, or a potential for ``\omega`` | Requires only the coordination numbers. |
| [`MeanField`](@ref) | ``\prod_i \hat\omega_i^{1 - 1/n_s}`` | a potential | A lower bound. |
| [`TetheredLaplace`](@ref) | Laplace's method with one particle held fixed | a potential | Exact in the high-stiffness limit, for orientationally locking bonds. |
| [`COMLaplace`](@ref) | Laplace's method in center of mass coordinates | a potential | Exact in the high-stiffness limit. |

In the table, ``b_s`` is the total number of bonds of ``s``, ``z_{s,i}`` the number of bonds of particle ``i``, ``d_\mathrm{t} = d(d+1)/2`` the number of rigid-body degrees of freedom of a particle, and ``\hat\omega_i`` the bond volume of particle ``i`` with all its neighbors held fixed, in units of ``\omega``.
The two Laplace solvers are numerically identical, and differ only in how they remove the global translations and rotations.
Among the approximations that do not require the full structure Hessian, the topological and compositional mean field approximations usually come closest to Laplace's method, while the treelike approximation overestimates ``\Omega_s`` for every structure with a loop.

The simplest model uses no potential at all and gives every bond the same volume ``\omega``, the argument of the solver, which defaults to 1.

```jldoctest entropy
julia> using Crafts, Roly

julia> model = EntropyModel(TreeLike(0.5));
```

The solvers `TreeLike`, `MeanFieldTopological` and `MeanFieldCompositional` accept this form.
The others require a bond potential, which is passed as the first argument.

## Bond potentials

[`RigidSpringPotential`](@ref) models a bond as a set of harmonic springs between two rigid clouds of patches, one attached to each of the two bonded binding sites.
The energy is lowest when every patch coincides with its partner.
The bond volume depends only on the total spring constant `k` and on the spread of the patches, so the constructors take only these.
In two dimensions, the patches are spread uniformly along a segment of length `σ` across the binding site.

```jldoctest entropy
julia> pot = RigidSpringPotential(0.5; k=100.0);
```

A larger `k` or a larger `σ` makes the bond stiffer, and therefore reduces its bond volume.
In three dimensions, the patches cover a `σx` by `σy` rectangle.

```jldoctest entropy
julia> pot3d = RigidSpringPotential(0.4, 0.6; k=100.0);
```

The patch positions can also be given explicitly, as a `d × n` matrix in the frame of the binding site.

```jldoctest entropy
julia> explicit = RigidSpringPotential([0.0 0.0; -0.25 0.25]; k=100.0);
```

The stiffness `k` may also be a vector, with one spring constant per patch, and different site colors can carry different patch clouds, as described in the docstring.
[`bondvolume`](@ref) returns the bond volume ``\omega`` of a single bond.

```jldoctest entropy
julia> round(bondvolume(pot); sigdigits=6)
0.109116
```

With a potential, the solvers give different results for structures with loops, and the mean field solver, being a lower bound, differs even for trees.
For the trimer of the chain from [Assembly systems](assemblysystems.md), a tree:

```jldoctest entropy
julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> for solver in (TreeLike(), MeanField(), TetheredLaplace(), COMLaplace())
           Ωs = partitionfunctions(AssemblySystem(rules, EntropyModel(pot, solver)))
           println(rpad(nameof(typeof(solver)), 16), round(Ωs[end]; sigdigits=5))
       end
TreeLike        0.07481
MeanField       0.015908
TetheredLaplace 0.07481
COMLaplace      0.07481
```

The treelike result and the two Laplace results agree, as they must for a tree.

## Strain and contact excess

Two quantities describe how well the patch clouds of a rigid spring bond fit together.
[`strainenergy`](@ref) is the energy that remains in the springs when they cannot all relax at once, which happens when the patch clouds of the two sites are incompatible.
[`contactexcess`](@ref) is the energy by which the bond lies above its own minimum when the two sites are placed as Roly.jl bonds them.
Both vanish for the constructors above.

```jldoctest entropy
julia> strainenergy(pot), contactexcess(pot)
(0.0, 0.0)
```

The Laplace and mean field solvers expand the potential about the pose in which Roly.jl places two bonded particles.
They therefore require the contact excess to vanish, and throw an error otherwise.
[`bondvolume`](@ref) integrates over all poses and does not have this restriction.
A strain energy lowers the effective bond strength: a bond contributes ``e^{\varepsilon - E_\mathrm{strain}}`` to a density, so the strain is subtracted from the bond energy.

## Custom bond potentials

Any callable that takes the poses of the two bonded binding sites can serve as a bond potential.

```jldoctest entropy
julia> mypotential(pose1, pose2) = 50.0 * sum(abs2, pose2.x - pose1.x);
```

The Laplace solvers use such a potential directly, by expanding it to second order about the bonded pose with automatic differentiation.
A potential that depends on the colors of the two sites defines [`bondenergy`](@ref) for its type instead, which receives the poses and colors of both sites.
The treelike and mean field solvers additionally require the bond volume, and therefore a method of [`bondvolume`](@ref), which has no general closed form and is defined only for `RigidSpringPotential`.
Defining [`checkpotential`](@ref) for a potential makes the [`AssemblySystem`](@ref) constructor verify that the potential can describe every bond of the rules, so that a mismatch is reported when the system is built rather than during a later calculation.

## Two-dimensional structures in three dimensions

A two-dimensional structure can be treated as a flat rigid body that moves in three dimensions.
The keyword `embed3d=true` of `EntropyModel` computes the partition functions accordingly.

```jldoctest entropy
julia> model3d = EntropyModel(TreeLike(); embed3d=true);
```

This is required for consistent kinetics, since the reaction rates of [Kinetics](kinetics.md) describe diffusion in three dimensions.
