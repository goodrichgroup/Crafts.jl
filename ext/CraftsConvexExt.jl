module CraftsConvexExt

using Crafts, Convex, LinearAlgebra, Statistics
using Crafts: _nspecies, _preprocessdesign, infapprox

_asindices(idxs) = idxs isa Number ? [Int(idxs)] : collect(Int, idxs)

# A failed solve still leaves values on the variable, and they generally violate the constraints, so
# the status has to be checked before those values are handed back.
function _checkstatus(problem, what)
    status = problem.status
    status == Convex.MOI.OPTIMAL && return

    if status in (Convex.MOI.INFEASIBLE, Convex.MOI.INFEASIBLE_OR_UNBOUNDED)
        throw(ArgumentError("no parameters satisfy the $what problem; the requested yields or " *
                            "concentration bounds cannot be met at once"))
    elseif status == Convex.MOI.DUAL_INFEASIBLE
        throw(ArgumentError("the $what problem is unbounded; constrain the bond energies or the " *
                            "total concentration"))
    end

    @warn "The $what solver returned $status; the result may be inaccurate, proceed with care."
    return
end

# Everything maxyielddesign and minenergydesign share: the preprocessed system, the ratio objective
# ρ_j/ρ_i for non-targets, the total particle density, and the relative-yield equalities.
function _designterms(M, idxs, omegas, relative_yields, preprocess)
    idxs = _asindices(idxs)
    nμ = _nspecies(M)

    if preprocess
        structure_mask, element_mask, idxs = _preprocessdesign(M, idxs)
        M = M[structure_mask, element_mask]
        omegas = omegas[structure_mask]
        missing_pars = findall(.!element_mask)
        nμ -= count(<=(nμ), missing_pars)
    else
        missing_pars = Int[]
    end

    i = first(idxs)
    others = setdiff(axes(M, 1), idxs)

    A = M[others, :] .- M[i, :]'
    s = omegas[others] ./ omegas[i]
    ns = vec(sum(M[:, 1:nμ]; dims=2))

    rest = idxs[2:end]
    dMs = M[[i], :] .- M[rest, :]
    rs = log.(relative_yields[1] .* omegas[rest]) .- log.(relative_yields[2:end] .* omegas[i])

    return (; M, omegas, nμ, idxs, A, s, ns, dMs, rs, missing_pars)
end

# The bond energies as a vector of scalar expressions rather than the slice `x[(nμ + 1):end]`.
# Convex cannot iterate an expression, so `mean` of a slice fails while `mean` of this vector builds
# the same affine atom; `maximum` and anything else the caller passes work on either.
_bondenergies(x, nμ, npars) = [x[i] for i in (nμ + 1):npars]

# Ties every bond type to a single energy by equating neighboring entries, which stays affine. With
# one bond type there is nothing to tie.
function _adduniform!(constraints, x, nμ, npars)
    npars > nμ + 1 && push!(constraints, x[(nμ + 2):npars] == x[(nμ + 1):(npars - 1)])
    return constraints
end

# The density of species i sums over every structure containing it, so holding the ratios φ_i : N_i
# fixed would equate two log-sum-exps, which is not a convex constraint: `logsumexp(ξ) <= c` is
# convex but `>= c` is not. What is convex is capping each species at its stoichiometric share of
# `maxdensity`, which is the same statement with the scale pinned rather than free. With a free
# scale the caps say nothing at all, since it can be sent to infinity. The shares sum to
# `maxdensity`, so these replace the total-density cap rather than joining it, and they are tight
# exactly when the mixture sits at the targets' stoichiometry.
function _stoichiometry(t, relative_yields, maxdensity)
    N = t.M[:, 1:(t.nμ)]
    counts = vec(sum(relative_yields .* N[t.idxs, :]; dims=1))
    all(>(0), counts) ||
        throw(ArgumentError("`target_stoichiometry` needs every species to appear in the targets, " *
                            "but species $(findall(iszero, counts)) do not. Use `preprocess=true` " *
                            "to drop them."))

    return N, maxdensity .* counts ./ sum(counts)
end

# The caps on densities, as pairs of the number of particles that every structure contributes and the largest density
function _densitycaps(t, relative_yields, maxdensity, target_stoichiometry)
    target_stoichiometry || return [t.ns => maxdensity]
    N, shares = _stoichiometry(t, relative_yields, maxdensity)
    return [N[:, i] => shares[i] for i in axes(N, 2)]
end

function _addcaps!(constraints, x, t, caps, active)
    for (counts, cap) in caps
        # Structures without the species contribute nothing and would take log(0) here
        rows = findall((counts .> 0) .& active)
        push!(constraints, Convex.logsumexp(t.M[rows, :] * x + log.(t.omegas[rows] .* counts[rows])) <= log(cap))
    end
    return constraints
end

# Starving a species suppresses the targets themselves, which both objectives resist, so every cap
# is expected to bind. Where one does not, the answer is off stoichiometry and has to say so.
function _checkstoichiometry(t, ξ, caps; rtol=1e-3)
    ρ = t.omegas .* exp.(t.M * ξ)
    slack = findall(((counts, cap),) -> dot(counts, ρ) < cap * (1 - rtol), caps)
    isempty(slack) || @warn "The stoichiometry caps came back slack for species $slack, which are " *
          "under-supplied relative to the targets; the densities are not at the " *
          "target stoichiometry."
    return
end

function _restore(ξ, missing_pars, infval)
    for m in missing_pars
        insert!(ξ, m, -Inf)
    end
    return infapprox(ξ, infval)
end

function Crafts.lineardesign(M::AbstractMatrix, idxs; optimizer, preprocess=true, refine=true,
                             atol=1e-6, silent=true, infval=100)
    idxs = _asindices(idxs)

    if preprocess
        structure_mask, element_mask, idxs = _preprocessdesign(M, idxs)
        M = M[structure_mask, element_mask]
        missing_pars = findall(.!element_mask)
    else
        missing_pars = Int[]
    end

    others = setdiff(axes(M, 1), idxs)
    if isempty(others)
        # every structure left is a target, so there is nothing to suppress
        ξ = zeros(size(M, 2))
        residual = -Inf
    else
        x = Variable(size(M, 2))
        problem = minimize(maximum(M[others, :] * x), M[idxs, :] * x == 0, x >= -1, x <= 1)
        Convex.solve!(problem, optimizer; silent)
        _checkstatus(problem, "lineardesign")
        ξ = vec([x.value;])
        residual = problem.optval
    end

    # Structures that also sit at zero excess free energy cannot be suppressed; if the caller allows
    # it, design for the smallest designable set that contains the targets instead.
    chimeras = setdiff(findall(isapprox.(M * ξ, 0.0; atol=atol)), idxs)
    if refine && !isempty(chimeras)
        @warn "Target set is not designable, optimizing for minimal enclosing designable set..."
        ξ, residual = Crafts.lineardesign(M, union(idxs, chimeras); optimizer, preprocess=false,
                                          refine=false, atol, silent, infval)
    end

    return _restore(ξ, missing_pars, infval), residual
end

# The logarithm of a sum of exponentials
function _logsum(v)
    m = maximum(v; init=-Inf)
    return isfinite(m) ? m + log(sum(y -> exp(y - m), v)) : m
end

# Solve a design problem with sums over all structures, with only those structures in the sums that matter.
# `solve(active)` returns the parameters, or `nothing` if the problem with the structures `active` alone is unbounded.
# Leaving out structures relaxes the problem, so parameters that satisfy the full problem are optimal. `terms(x)`
# returns the logarithms of all terms of each sum relative to its bound, one vector per sum with one entry per
# structure.
function _solveactive(solve, terms, t; tol=1e-4, nadd=100)
    active = falses(size(t.M, 1))
    active[t.idxs] .= true
    active[t.ns .<= 2] .= true
    while true
        x = solve(active)
        if isnothing(x)
            all(active) &&
                throw(ArgumentError("the design problem is unbounded; constrain the bond energies or the total " *
                                    "concentration"))
            weights = -t.ns
        else
            sums = terms(x)
            violation = maximum(_logsum, sums)
            violation <= tol && return x
            all(active) &&
                error("The solver found no accurate solution of the design problem. A bound is exceeded by a " *
                      "factor of $(exp(violation)).")
            weights = reduce((v, w) -> max.(v, w), sums)
        end
        left = findall(.!active)
        active[first(sort(left; by=s -> -weights[s]), nadd)] .= true
    end
end

function _densityterms(t, caps, x)
    logρ = t.M * x .+ log.(t.omegas)
    return [logρ .+ log.(counts) .- log(cap) for (counts, cap) in caps]
end

# The terms ρ_j/ρ_i of the non-targets
function _ratioterms(t, x)
    logρ = t.M * x .+ log.(t.omegas)
    logratios = logρ .- logρ[first(t.idxs)]
    logratios[t.idxs] .= -Inf
    return logratios
end

function _designproblem(t, caps, active, objective, constraints, x; uniform_energy, optimizer, silent, what)
    uniform_energy && _adduniform!(constraints, x, t.nμ, size(t.M, 2))
    _addcaps!(constraints, x, t, caps, active)
    isempty(t.rs) || push!(constraints, t.dMs * x == t.rs)
    problem = minimize(objective, constraints)
    Convex.solve!(problem, optimizer; silent)
    problem.status == Convex.MOI.DUAL_INFEASIBLE && return problem, nothing
    _checkstatus(problem, what)
    return problem, vec(x.value)
end

function Crafts.maxyielddesign(M::AbstractMatrix, idxs; omegas, maxdensity, relative_yields=nothing,
                               energy_budget=1, energy_measure=mean, uniform_energy=false,
                               target_stoichiometry=false, optimizer, preprocess=true, silent=true,
                               infval=100)
    nidx = idxs isa Number ? 1 : length(idxs)
    relative_yields = something(relative_yields, ones(nidx))
    t = _designterms(M, idxs, omegas, relative_yields, preprocess)
    npars = size(t.M, 2)
    npars > 1 || return _restore([0.0], t.missing_pars, infval), -Inf

    caps = _densitycaps(t, relative_yields, maxdensity, target_stoichiometry)
    others = setdiff(axes(t.M, 1), t.idxs)
    residual = Ref(-Inf)
    terms(x) = push!(_densityterms(t, caps, x), _ratioterms(t, x) .- residual[])
    ξ = _solveactive(terms, t) do active
        x = Variable(npars)
        constraints = Convex.Constraint[energy_measure(_bondenergies(x, t.nμ, npars)) <= energy_budget]
        rows = active[others]
        objective = Convex.logsumexp(t.A[rows, :] * x + log.(t.s[rows]))
        problem, solution = _designproblem(t, caps, active, objective, constraints, x; uniform_energy, optimizer,
                                           silent, what="maxyielddesign")
        residual[] = problem.optval
        return solution
    end
    target_stoichiometry && _checkstoichiometry(t, ξ, caps)
    return _restore(ξ, t.missing_pars, infval), residual[]
end

function Crafts.minenergydesign(M::AbstractMatrix, idxs; minyield, omegas, maxdensity,
                                relative_yields=nothing, energy_measure=mean, uniform_energy=false,
                                target_stoichiometry=false, optimizer, preprocess=true, silent=true,
                                infval=100)
    nidx = idxs isa Number ? 1 : length(idxs)
    relative_yields = something(relative_yields, ones(nidx))

    # The relative-yield equalities pin ρ_j/ρ_i, so the targets hold a fixed multiple K of ρ_i and
    # their combined yield is K/(K+R). A floor on that yield is an upper bound on R.
    K = sum(relative_yields) / relative_yields[1]
    0 < minyield < 1 || throw(ArgumentError("`minyield` must lie in (0, 1)."))
    maxratio = log(K * (1 - minyield) / minyield)

    t = _designterms(M, idxs, omegas, relative_yields, preprocess)
    npars = size(t.M, 2)
    npars > 1 || return _restore([0.0], t.missing_pars, infval), -Inf

    caps = _densitycaps(t, relative_yields, maxdensity, target_stoichiometry)
    others = setdiff(axes(t.M, 1), t.idxs)
    residual = Ref(-Inf)
    terms(x) = push!(_densityterms(t, caps, x), _ratioterms(t, x) .- maxratio)
    ξ = _solveactive(terms, t) do active
        x = Variable(npars)
        rows = active[others]
        constraints = Convex.Constraint[Convex.logsumexp(t.A[rows, :] * x + log.(t.s[rows])) <= maxratio]
        objective = energy_measure(_bondenergies(x, t.nμ, npars))
        problem, solution = _designproblem(t, caps, active, objective, constraints, x; uniform_energy, optimizer,
                                           silent, what="minenergydesign")
        residual[] = problem.optval
        return solution
    end
    target_stoichiometry && _checkstoichiometry(t, ξ, caps)
    return _restore(ξ, t.missing_pars, infval), residual[]
end

end # module CraftsConvexExt
