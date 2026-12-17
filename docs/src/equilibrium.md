# Equilibrium

```@meta
CurrentModule = Crafts
```

In ideal aggregation, the equilibrium number density of a structure ``s`` is

```math
\rho_s = \Omega_s \, e^{\beta \left( \sum_{\alpha=1}^{m} n_s^\alpha \mu_\alpha - E_s \right)} ,
```

with the entropic partition function ``\Omega_s``, the particle counts ``n_s^\alpha``, the chemical potentials ``\mu_\alpha`` and the energy ``E_s = -\sum_\tau b_s^\tau \varepsilon_\tau`` of ``s`` at its minimum.
In the units of Crafts.jl (``\beta = 1``), the logarithm of the densities is linear in the parameters,

```math
\log \rho_s = \sum_{\alpha=1}^{m} n_s^\alpha \mu_\alpha + \sum_\tau b_s^\tau \varepsilon_\tau + \log \Omega_s ,
```

that is, ``\log \rho = M \xi + \log \Omega``, where ``M`` is the composition matrix of [Assembly systems](assemblysystems.md) and ``\xi = (\mu_1, \dots, \mu_m, \varepsilon_1, \dots, \varepsilon_k)`` collects the chemical potentials and the bond energies.
Every function on this page accepts either this vector ``\xi`` or the pair of total particle densities ``\phi_\alpha`` and bond energies ``\varepsilon_\tau``, and the two forms give the same results.

## From concentrations to chemical potentials

In most applications the total particle densities ``\phi_\alpha`` are known rather than the chemical potentials.
The two are related by the conservation laws

```math
\phi_\alpha = \sum_{s} n_s^\alpha \rho_s ,
```

one per species.
Since the right-hand side is convex in the chemical potentials, these equations have a unique solution, which [`topotentials`](@ref) computes and returns as the full vector ``\xi``.

```jldoctest eq
julia> using Crafts, Roly

julia> rules = BindingRules([1 1 2 3; 2 1 3 3], UnitSquare);

julia> asys = AssemblySystem(rules, EntropyModel(TreeLike()));

julia> ϕs, εs = fill(0.1, 3), fill(8.0, 2);

julia> ξ = topotentials(asys, ϕs, εs);

julia> length(ξ) == nspecies(asys) + nbonds(asys)
true
```

[`chemicalpotentials`](@ref) returns only the chemical potentials ``\mu_\alpha``.

## Densities and yields

[`densities`](@ref) returns the number densities ``\rho_s`` of all structures, and [`yields`](@ref) the yields ``Y_s = \rho_s / \sum_{s'} \rho_{s'}``, the fraction of all structures that are copies of ``s``.
[`particledensities`](@ref) returns the total density of each species summed over all structures, which recovers the ``\phi_\alpha`` that the chemical potentials were solved for.

```jldoctest eq
julia> round.(densities(asys, ϕs, εs); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.0135  0.0018  0.0135  0.0117  0.0117  0.0748

julia> round.(yields(asys, ϕs, εs); digits=4)'
1×6 adjoint(::Vector{Float64}) with eltype Float64:
 0.1063  0.0144  0.1063  0.092  0.092  0.5891

julia> round.(particledensities(asys, ϕs, εs); digits=4)'
1×3 adjoint(::Vector{Float64}) with eltype Float64:
 0.1  0.1  0.1
```

At these bond energies the trimer, the last structure, accounts for 59% of all structures.
The functions [`logdensities`](@ref), [`logyields`](@ref) and [`logparticledensities`](@ref) return the logarithms of the same quantities, which avoids underflow when the densities span many orders of magnitude.

## Derivatives

The Jacobians give the response of the densities and yields to the parameters.

```jldoctest eq
julia> size(yield_jacobian(asys, ϕs, εs))
(6, 5)
```

Each row corresponds to a structure.
When the Jacobian is called with ``\xi``, its columns are the derivatives with respect to the entries of ``\xi``.
When it is called with ``\phi_\alpha`` and ``\varepsilon_\tau``, its columns are the derivatives with respect to the particle densities followed by the bond energies, with the chemical potentials adjusting so that the conservation laws remain satisfied.
[`density_jacobian`](@ref) and [`particledensity_jacobian`](@ref) follow the same conventions.
