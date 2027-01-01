# Design

```@meta
CurrentModule = Crafts
```

The equilibrium calculation maps parameters to yields.
The design functions solve the inverse problem: given a target structure, they find the particle densities and bond energies that make it dominate the equilibrium population.
Since ``\log \rho_s`` is linear in the parameters ``\xi`` (see [Equilibrium](equilibrium.md)), these problems are convex and can be solved reliably.

## Setup

The design problems are formulated with [Convex.jl](https://jump.dev/Convex.jl/stable/), which has to be loaded together with a solver.
Crafts.jl does not include a solver.
[Clarabel](https://clarabel.org) is a good default, since it is written in Julia and adds no binary dependency.

```julia
using Pkg
Pkg.add(["Convex", "Clarabel"])
```

The design functions become available once Convex.jl is loaded, and each of them takes the solver as the keyword `optimizer`.
[`maxyielddesign`](@ref) and [`minenergydesign`](@ref) also require `maxdensity`, an upper bound on the total particle density.
Both throw an error if the solver does not find parameters that satisfy all bounds.

## Maximizing the yield within an energy budget

[`maxyielddesign`](@ref) maximizes the yield of the target within a budget on the bond energies.
For the chain of three square species, with the trimer as the target:

```jldoctest design
julia> using Crafts, Roly, Convex, Clarabel

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> asys = AssemblySystem(rules, EntropyModel(TreeLike()); verbose=false);

julia> ξ, residual = maxyielddesign(asys, 6; maxdensity=1, energy_budget=8.0, optimizer=Clarabel.Optimizer);

julia> round.(ξ; digits=3)'
1×5 adjoint(::Vector{Float64}) with eltype Float64:
 -5.485  -8.125  -5.485  8.0  8.0
```

The returned ``\xi`` holds the three chemical potentials followed by the two bond energies, in the order that [`densities`](@ref) expects.
Structure 6 is the trimer.

```jldoctest design
julia> M, Ωs = compositionmatrix(asys), partitionfunctions(asys);

julia> round.(yields(ξ, M, Ωs); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0678  0.0048  0.0678  0.0598  0.0598  0.74
```

The trimer reaches a yield of 74%, compared with 59% for the same bond energies at equal particle densities (see [Equilibrium](equilibrium.md)).
The optimum assigns a lower chemical potential to the central species 2 than to the two end species.
The second return value is the residual ``\log \sum_{s \neq t} \rho_s / \rho_t``, with ``t`` the target, so a smaller residual is better.

The budget bounds `energy_measure` of the bond energies, which is `mean` by default and can be any function of them, for example `maximum` to bound the strongest bond rather than the average.
It is an upper bound rather than a prescribed value.
Stronger bonds also favor larger off-target structures, so the optimum may lie below the budget.
With `uniform_energy=true`, all bond types share a single energy, as in an experiment that offers only one interaction strength.
With `target_stoichiometry=true`, the species are supplied in the ratio in which the target contains them.
Since holding that ratio exactly is not a convex constraint, each species is instead bounded by its share of `maxdensity`, and a warning reports any solution in which one of these bounds is not attained.

Several targets can be designed for at once by passing several indices, and `relative_yields` sets the ratios of their densities.

## Minimizing the bond energies at a given yield

[`minenergydesign`](@ref) solves the opposite problem: it finds the weakest bonds that still reach a prescribed yield.
Strong bonds are hard to realize experimentally and slow down equilibration, so this formulation is often the more practical one.

```jldoctest design
julia> ξ, residual_energy = minenergydesign(asys, 6; maxdensity=1, minyield=0.9, optimizer=Clarabel.Optimizer);

julia> round(residual_energy; digits=3)
10.171

julia> round.(yields(ξ, M, Ωs); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0254  0.0007  0.0254  0.0243  0.0243  0.9
```

The yield constraint is attained exactly, since any weaker bonds would violate it.
Here `energy_measure` selects the quantity that is minimized, and the second return value is its value at the optimum.

## Designability

[`lineardesign`](@ref) addresses a more basic question: whether any choice of parameters isolates the target at all.
It places the target at zero excess free energy and pushes every other structure below it.
If every other structure lies strictly below, scaling up the parameters drives the yield of the target to 100%.
When this is impossible, the target is not designable.
With `refine=true`, `lineardesign` then returns the smallest designable set of structures that contains the target.
[`isdesignable`](@ref) returns whether a target is designable.
If the list of structures is incomplete, it can show that a target is not designable, but not that it is, and the result is `missing` in the second case.
