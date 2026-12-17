# Assembly systems

```@meta
CurrentModule = Crafts
```

An [`AssemblySystem`](@ref) is the central object of Crafts.jl.
It combines a set of binding rules, which determine the set ``\mathcal{S}`` of structures that can form, with an [`EntropyModel`](@ref), which determines the entropic partition function ``\Omega_s`` of each structure ``s \in \mathcal{S}``.
All equilibrium, kinetic and design calculations take an assembly system as their input.

## Binding rules

Binding rules are defined with Roly.jl.
Each row of the bond table states that a site of one species may bind a site of another, in the form `[species1 site1 species2 site2]`.

```jldoctest asys
julia> using Crafts, Roly

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare)
2d BindingRules[n=3, k=2]
```

Here all three species are unit squares, `n` is the number of species and `k` the number of bond types.
The particle species Roly.jl provides, and how to define new ones, are described in the [Roly.jl documentation](https://goodrichgroup.github.io/Roly.jl/dev/).

## Building the system

The second ingredient is an entropy model.
The simplest one, [`TreeLike`](@ref), treats every structure as a tree in which each bond contributes the same bond volume.
[Entropy models](entropy.md) describes the alternatives.

```jldoctest asys
julia> asys = AssemblySystem(rules, EntropyModel(TreeLike()))
AssemblySystem[n=3, k=2]
```

Constructing the system does not enumerate anything.
The structures, their composition matrix and their partition functions are computed when first needed, and cached.

```jldoctest asys
julia> nstructures(asys)
6

julia> compositionmatrix(asys)
6×5 Matrix{Int64}:
 1  0  0  0  0
 0  1  0  0  0
 0  0  1  0  0
 1  1  0  1  0
 0  1  1  0  1
 1  1  1  1  1
```

Each row of the composition matrix describes one structure, and the structures are ordered by size.
The first ``m`` columns, with ``m`` the number of species, hold the particle counts ``n_s^\alpha``, and the remaining columns the numbers ``b_s^\tau`` of bonds of each type ``\tau``.
The bond types are identified by the colors of the two binding sites they join, and are ordered as in `Roly.bonded_colors(rules)`, which need not be the order of the rows of the bond table.
The bond energies ``\varepsilon_\tau`` are given in the same order.
Here the rows are the three monomers, the dimers of species 1 and 2 and of species 2 and 3, and the trimer.

[`partitionfunctions`](@ref) returns ``\Omega_s`` for every structure.

```jldoctest asys
julia> round.(partitionfunctions(asys); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 6.2832  6.2832  6.2832  6.2832  6.2832  6.2832
```

In the treelike approximation with the default bond volume ``\omega = 1``, every structure has ``\Omega_s = |\mathrm{SO}(2)| \, \omega^{n_s - 1} / \sigma_s = 2\pi``, since none of these structures has a rotational symmetry (``\sigma_s = 1``).

[`structures`](@ref) returns the structures themselves, as Roly.jl polyforms that carry the full geometry.

```jldoctest asys
julia> trimer = structures(asys)[end]
Polyform{2}[n=3]

julia> nbonds(trimer), symmetrynumber(trimer)
(2, 1)
```

## Limiting the enumeration

A set of binding rules may allow far more structures than are of interest, or infinitely many.
The keyword `maxsize` restricts the system to structures of at most that many particles.

```jldoctest asys
julia> small = AssemblySystem(rules, EntropyModel(TreeLike()); maxsize=2, verbose=false);

julia> nstructures(small)
5

julia> iscomplete(small)
false
```

Every result computed from a truncated system is an approximation, since the missing structures also take up particles.
A truncated system therefore warns when it first enumerates, which `verbose=false` suppresses.
[`iscomplete`](@ref) reports whether the enumeration covered every structure the rules allow, and returns `missing` before anything has been enumerated.

The number of structures can be determined before committing to the enumeration.
[`countstructures`](@ref) counts them exactly when the count is cheap, and estimates it statistically otherwise.

```jldoctest asys
julia> countstructures(asys)
PolyformCount[n=6, exact, maxsize=3, Complete]
```
