# Kinetics

```@meta
CurrentModule = Crafts
```

The equilibrium densities describe the state the system eventually reaches.
How it gets there is described by the rate equations of the assembly, in which structures form by the binding of two smaller structures and decay by the reverse process.

## Reaction networks

A [`ReactionNetwork`](@ref) contains every reaction ``i + j \rightleftharpoons k`` in which two structures ``i`` and ``j`` combine into a structure ``k``, or equivalently every way in which a structure can split into two.

```jldoctest kin
julia> using Crafts, Roly

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> asys = AssemblySystem(rules, EntropyModel(TreeLike(); embed3d=true));

julia> net = ReactionNetwork(asys)
ReactionNetwork[4/4 reactions active]

julia> reactions(net)
4-element Vector{Tuple{Int64, Int64, Int64}}:
 (1, 2, 4)
 (2, 3, 5)
 (1, 5, 6)
 (4, 3, 6)
```

Each triple `(i, j, k)` indexes into `structures(asys)` and states that structures `i` and `j` combine into structure `k`.
Here the trimer, structure 6, forms in two ways, from monomer 1 and dimer 5, or from dimer 4 and monomer 3.
The keyword `maxbonds` excludes reactions that break more than that many bonds at once.

Indexing the network returns a [`Reaction`](@ref), which gives access to the structures involved.

```jldoctest kin
julia> rxn = net[3]
Reaction[1 + 5 ⟷ 6, 1 bond(s)]

julia> indices(rxn)
(1, 5, 6)

julia> bondcounts(rxn)
2-element Vector{Int64}:
 1
 0

julia> nparticles(product(rxn))
3
```

[`bondcounts`](@ref) gives the number of bonds of each type that the reaction forms, [`reactants`](@ref) the two reacting structures, [`product`](@ref) the structure that forms, [`cut`](@ref) the bonds that are broken when the product splits, and [`halves`](@ref) the part of the product that each reactant becomes.

## Rate equations

Each reaction ``r: i + j \rightleftharpoons k`` has a forward rate ``k_r^+`` and a backward rate ``k_r^-``.
The densities evolve according to

```math
\frac{d\rho_k}{dt} = \sum_r \left[ k_r^+ \rho_i \rho_j - k_r^- \frac{\rho_i^\mathrm{eq} \rho_j^\mathrm{eq}}{\rho_k^\mathrm{eq}} \, \rho_k \right] ,
```

summed over the reactions that form ``k``, with the corresponding terms of opposite sign for the reactants ``i`` and ``j``.
Here ``\rho_s^\mathrm{eq}`` are the equilibrium densities.
The rates are thus attempt frequencies: the dissociation rate of a reaction is its backward rate scaled by the equilibrium constant.
If the forward and backward rates are equal, every reaction is in detailed balance at equilibrium, and the rate equations relax to the equilibrium densities of [Equilibrium](equilibrium.md).
With unequal rates, the stationary state of the rate equations is in general not the equilibrium state.

All rates are 1 by default.
[`rate!`](@ref) sets them from a kernel, any function that maps a `Reaction` to a rate.

```jldoctest kin
julia> rate!(net; fwdkernel=rxn -> 1.0 + nparticles(product(rxn)));

julia> fwdrates(net)
4-element Vector{Float64}:
 3.0
 3.0
 4.0
 4.0

julia> isdetailedbalanced(net)
true
```

The backward kernel defaults to the forward one, so the network remains in detailed balance, which [`isdetailedbalanced`](@ref) confirms.
Rates must be finite and nonnegative, and a rate of zero deactivates a reaction.
The kernels can also be passed to the constructor, as `ReactionNetwork(asys; fwdkernel, bwdkernel)`.

### Symmetric structures

A kernel gives the rate for a single way to combine the two reactants.
The number of ways depends on the symmetry of the structures, and `rate!` accounts for it by multiplying the forward and the backward rate of every reaction with the statistical factor

```math
\frac{\sigma_i \sigma_j}{\sigma_k} ,
```

where ``\sigma_s`` is the symmetry number of structure ``s``, the number of rotations that map it onto itself.
The factor is 1 if none of the three structures is symmetric.

As an example, a single species of squares can form a closed ring of four, which has the symmetry number 4.

```jldoctest kin
julia> rings = AssemblySystem(BindingRules([1 1 1 4], [UnitSquare]), EntropyModel(TreeLike(); embed3d=true));

julia> symmetrynumber.(structures(rings))
4-element Vector{Int64}:
 1
 1
 1
 4

julia> ringnet = ReactionNetwork(rings);

julia> monomertrimer = findall(rxn -> minmax(rxn[1], rxn[2]) == (1, 3), reactions(ringnet));

julia> fwdrates(ringnet)[monomertrimer]
4-element Vector{Float64}:
 0.25
 0.25
 0.25
 0.25
```

The network contains one reaction between monomer and trimer for each of the four squares that can leave the ring.
In the forward direction these four reactions are the same event, since a trimer has a single gap for the fourth square, and their rates add up to 1.
In the backward direction the factor cancels the symmetry number in the equilibrium density of the ring, so each of the four squares leaves at the same rate as from a structure without symmetry.

## Diffusion-limited rates

The default rates set the time scale arbitrarily.
Two kernels derive the forward rates instead from the diffusion of the reacting structures, each modeled as a rigid cluster of spheres in a fluid of unit viscosity.
[`smoluchowskirate`](@ref) is the rate ``4\pi D R`` at which two spheres with relative diffusion constant ``D`` and contact distance ``R`` meet, irrespective of their orientation.
[`orientedbindingrate`](@ref) additionally requires the two binding sites to face each other, within reactive patches of a given size.

```jldoctest kin
julia> dimers = AssemblySystem(BindingRules([1 1 2 3], UnitSquare), EntropyModel(TreeLike(); embed3d=true));

julia> round.(fwdrates(ReactionNetwork(dimers; fwdkernel=smoluchowskirate)); sigdigits=5)
1-element Vector{Float64}:
 2.6667

julia> round.(fwdrates(ReactionNetwork(dimers; fwdkernel=orientedbindingrate)); sigdigits=5)
1-element Vector{Float64}:
 0.31601
```

The orientational requirement reduces the rate by about a factor of eight here.
The keyword `siteradius` of `orientedbindingrate` sets the size of the reactive patches.
A larger patch gives a faster rate, and patches covering the whole sphere recover the Smoluchowski rate.

```jldoctest kin
julia> kernel(rxn) = orientedbindingrate(rxn; siteradius=1.0);

julia> round.(fwdrates(ReactionNetwork(dimers; fwdkernel=kernel)); sigdigits=5)
1-element Vector{Float64}:
 0.73293
```

### Hydrodynamic model

A structure is modeled as a rigid cluster of spheres in a fluid of unit viscosity.
[`frictiontensor`](@ref) assembles the ``6 \times 6`` grand friction tensor of such a cluster from the positions and radii of the spheres, using Rotne-Prager-Yamakawa pair mobilities.
Its blocks couple translations and rotations about the origin.

```jldoctest kin
julia> θ = frictiontensor([[0.0, 0, 0], [1.2, 0, 0]], [0.5, 0.5]);

julia> size(θ)
(6, 6)
```

[`diffusiontensor`](@ref) inverts it about the center of diffusion of the cluster, and [`diffusionconstants`](@ref) returns the orientationally averaged translational and rotational diffusion constants.
A polyform can be passed directly, in which case each particle contributes one sphere at the origin of its frame.
The radius of this sphere is the inradius of the species, the smallest distance of the contact plane of a binding site from the frame origin.
Two bonded sites coincide, so the spheres of two bonded particles touch but do not overlap.
A particle whose species is a `MetaParticleSpecies` contributes instead the spheres of the particles of the polyform that the species wraps, recursively if these are meta-particles themselves.
The hydrodynamic model of a structure therefore depends only on the positions of its underlying particles.

```jldoctest kin
julia> round.(diffusionconstants([[0.0, 0, 0], [1.2, 0, 0]], [0.5, 0.5]); sigdigits=5)
(0.075157, 0.092968)

julia> round.(diffusionconstants(structures(dimers)[end]); sigdigits=5)
(0.079577, 0.098524)
```

### Two-dimensional systems

All rates are three-dimensional.
The mobilities are given by Stokes' law ``1/(6\pi r)`` and the Rotne-Prager-Yamakawa tensor built from the three-dimensional Oseen kernel, and the Smoluchowski rate is the steady-state flux onto an absorbing sphere in three dimensions.
None of these has a two-dimensional counterpart.
A disk in an unbounded two-dimensional Stokes flow has no finite mobility, since the flow cannot be brought to rest at infinity (Stokes' paradox), and the capture rate of an absorbing disk decays as ``4\pi D / \log(4 D t / R^2)`` instead of approaching a constant.

A two-dimensional structure is therefore treated as a flat rigid cluster of spheres suspended in a three-dimensional fluid, with its coordinates padded by ``z = 0``.
The rates are the same whether or not the entropy model embeds the structure, but the partition functions are not.
An entropy model without `embed3d=true` computes ``\Omega_s`` in two dimensions, while the rates describe motion in three.
The two are combined in the dissociation rates, which follow from the forward rates and the equilibrium densities, so the mismatch does not reduce to a change of the overall time scale.
A two-dimensional system should therefore use an entropy model with `embed3d=true`, as above, and [`ReactionNetwork`](@ref) warns otherwise.

## Time integration

[`simulate_kinetics`](@ref) integrates the rate equations, by default starting from free monomers at the total particle densities.

```jldoctest kin
julia> ts, ρs = simulate_kinetics(net, fill(0.1, 3), fill(8.0, 2); T=1000.0);

julia> size(ρs, 1) == nstructures(asys)
true

julia> round.(ρs[:, end]; digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0399  0.0159  0.0399  0.024  0.024  0.0361
```

`ρs` holds the number densities, one column per time point in `ts`.
The keyword `saveat` selects the time points, `initial_densities` sets a different initial state, and the remaining keywords are passed to the ODE solver.

```jldoctest kin
julia> ts, ρs = simulate_kinetics(net, fill(0.1, 3), fill(8.0, 2); T=1000.0, saveat=0:100:1000);

julia> length(ts)
11
```
