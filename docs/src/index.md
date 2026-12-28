# Crafts.jl

```@meta
CurrentModule = Crafts
```

Crafts.jl (Combinatorial Analysis Framework for Targeted Self-assembly) computes, and optimizes, the equilibrium and kinetic properties of mixtures of self-assembling particles.
It starts from a set of binding rules defined with its partner package [Roly.jl](https://github.com/goodrichgroup/Roly.jl), which enumerates every structure the rules allow.
For each structure `s`, Crafts.jl computes the entropic partition function ``\Omega_s``, which accounts for the rotational and vibrational freedom of the structure, and from it the equilibrium number density

```math
\rho_s = \Omega_s \, e^{\beta \left( \sum_{\alpha=1}^{m} n_s^\alpha \mu_\alpha - E_s \right)} .
```

Here ``m`` is the number of particle species, ``n_s^\alpha`` the number of particles of species ``\alpha`` in ``s``, ``\mu_\alpha`` the chemical potential of species ``\alpha``, ``E_s`` the energy of ``s`` at its minimum, and ``\beta = (k_\mathrm{B} T)^{-1}`` the inverse temperature.
This is the law of mass action for ideal aggregation, the dilute limit in which structures do not interact with each other, and it holds for structures that are rigid, with a unique and narrow energy minimum.
The chemical potentials follow from the total number densities ``\phi_\alpha`` of the particles through the conservation laws

```math
\phi_\alpha = \sum_{s} n_s^\alpha \rho_s ,
```

which Crafts.jl solves numerically.
The theory, and the approximations for ``\Omega_s`` that Crafts.jl implements, are derived in the reference given below.

With Crafts.jl you can

- compute the equilibrium number densities and yields of all structures, and their derivatives with respect to concentrations and bond energies,
- choose between several approximations for the entropic partition function, from the treelike approximation to Laplace's method for an explicit bond potential,
- integrate the rate equations of the assembly in time, with rates from diffusion-limited binding,
- analyze the relaxation modes of the system around equilibrium,
- design the concentrations and bond energies that maximize the yield of a chosen target structure.

## Installation

Neither package is registered yet.
To install both, run

```julia
using Pkg
Pkg.add(url="https://github.com/goodrichgroup/Roly.jl")
Pkg.add(url="https://github.com/goodrichgroup/Crafts.jl")
```

## A first example

Consider three species of square particles that bind into a chain, species 1 to species 2 and species 2 to species 3.
The binding rules come from Roly.jl, and an [`AssemblySystem`](@ref) combines them with a model for the entropic partition function.

```jldoctest quickstart
julia> using Crafts, Roly

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> asys = AssemblySystem(rules, EntropyModel(TreeLike(); embed3d=true))
AssemblySystem[n=3, k=2]
```

The display gives the number of species `n` and the number of bond types `k`.
The structures the rules allow are enumerated on first use, here three monomers, two dimers and the trimer.

```jldoctest quickstart
julia> nparticles.(structures(asys))'
1×6 adjoint(::Vector{Int64}) with eltype Int64:
 1  1  1  2  2  3
```

The equilibrium number densities follow from the total particle densities ``\phi_\alpha`` and the bond energies ``\varepsilon``, in units of ``k_\mathrm{B} T``.

```jldoctest quickstart
julia> ϕs, εs = fill(0.1, 3), fill(8.0, 2);

julia> round.(densities(asys, ϕs, εs); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0399  0.0159  0.0399  0.024  0.024  0.0361
```

The last entry is the trimer.
[`yields`](@ref) returns the same densities as fractions of all structures present, which puts the trimer at 20%.

The approach to this equilibrium follows from the rate equations of the assembly.
A [`ReactionNetwork`](@ref) collects every reaction in which two structures combine into a third, and [`simulate_kinetics`](@ref) integrates the rate equations, starting from free monomers.

```jldoctest quickstart
julia> net = ReactionNetwork(asys)
ReactionNetwork[4/4 reactions active]

julia> ts, ρs = simulate_kinetics(net, ϕs, εs; T=1000.0);

julia> round.(ρs[:, end]; digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0399  0.0159  0.0399  0.024  0.024  0.0361
```

`ρs` holds the number densities, one column per time point in `ts`, and by the end of the integration they have reached the equilibrium computed above.

## Contents

- [Assembly systems](assemblysystems.md) describes how structures are enumerated and how their composition and partition functions are stored.
- [Entropy models](entropy.md) describes the approximations for the entropic partition function, the bond potentials they use, and how to define a custom potential.
- [Equilibrium](equilibrium.md) covers number densities, yields and their derivatives.
- [Kinetics](kinetics.md) covers reaction networks, diffusion-limited reaction rates and the integration of the rate equations.
- [Stability](stability.md) covers the relaxation modes and the correlation time around equilibrium.
- [Design](design.md) covers the inverse problem of choosing concentrations and bond energies for a target structure.
- [API reference](api.md) documents every exported function.

## References

The statistical mechanics behind Crafts.jl, including the derivation of the equilibrium number densities and of the approximations for ``\Omega_s``, is given in

> M. C. Hübl and C. P. Goodrich, Statistical mechanics of structure formation from anisotropic components, [arXiv:2612.24582](https://arxiv.org/abs/2612.24582) (2026).

The structure enumeration in Roly.jl is described in

> M. C. Hübl and C. P. Goodrich, Accessing Semiaddressable Self-Assembly with Efficient Structure Enumeration, [Phys. Rev. Lett. 134, 058204 (2025)](https://doi.org/10.1103/physrevlett.134.058204).
