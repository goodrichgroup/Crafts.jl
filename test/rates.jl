@testset "rates" begin
    # A single sphere must reproduce Stokes drags, 6πηr and 8πηr³
    r = 0.7
    θ = Crafts.frictiontensor([[0.0, 0, 0]], [r])
    @test θ ≈ θ'
    @test θ[1, 1] ≈ θ[2, 2] ≈ θ[3, 3] ≈ 6π * r
    @test θ[4, 4] ≈ θ[5, 5] ≈ θ[6, 6] ≈ 8π * r^3
    @test all(iszero, θ[1:3, 4:6]) # no translation-rotation coupling for a sphere
    Dl, Dr = Crafts.diffusionconstants([[0.0, 0, 0]], [r])
    @test Dl ≈ inv(6π * r)
    @test Dr ≈ inv(8π * r^3)

    # The two Rotne-Prager-Yamakawa branches have to meet where they change over
    for (ri, rj) in ((0.5, 0.5), (1.0, 1.0)), dir in ([1.0, 0, 0], [1, 1, 1] / sqrt(3), [0, 0, 1.0])
        R = ri + rj
        @test Crafts.rotneprager((R + 1e-9) * dir; ri, rj) ≈ Crafts.rotneprager((R - 1e-9) * dir; ri, rj) atol = 1e-8
    end
    @test Crafts.rotneprager([0.0, 0, 0]; ri=0.5, rj=0.5) ≈ Matrix(I(3) * Crafts.mobility(0.5))
    @test_throws ArgumentError Crafts.rotneprager([0.4, 0, 0]; ri=0.3, rj=0.9)

    # Friction is a tensor, so rotating the whole cluster conjugates it rather than changing it.
    Q = [0 -1 0; 1 0 0; 0 0 1.0]
    cluster, rcl = [[0.0, 0, 0], [1.1, 0, 0], [0.4, 0.9, 0]], [0.5, 0.5, 0.5]
    θc = Crafts.frictiontensor(cluster, rcl)
    θq = Crafts.frictiontensor([Q * x for x in cluster], rcl)
    @test θq ≈ [Q zeros(3, 3); zeros(3, 3) Q] * θc * [Q zeros(3, 3); zeros(3, 3) Q]'
    @test θc ≈ θc'

    # Friction cannot depend on how the particles are numbered.
    cl, rcl = [[0.0, 0, 0], [1.1, 0, 0], [0.4, 0.9, 0]], [0.5, 0.5, 0.5]
    @test Crafts.frictiontensor(cl, rcl) ≈ Crafts.frictiontensor(cl[[3, 1, 2]], rcl[[3, 1, 2]])
    @test eltype(Crafts.frictiontensor(Vector{Float32}.(cl), Float32.(rcl))) == Float32

    # The center of diffusion is by definition the point where the coupling block is symmetric.
    for (xs, rs) in ((cl, rcl), ([[-1.0, 0, 0], [1.0, 0, 0]], [0.3, 0.9]))
        D = Crafts.diffusiontensor(xs, rs)
        @test D[1:3, 4:6] ≈ D[1:3, 4:6]' atol = 1e-12 * maximum(abs, D)
    end

    # Widening the caps to cover the spheres recovers the isotropic Smoluchowski limit.
    @test Crafts.orientedbindingrate(; D=0.4, Dr1=0.1, δ1=π, Dr2=0.1, δ2=π, R=2.0) ≈
          Crafts.smoluchowskirate(; D=0.4, R=2.0)
    # and nothing oriented can ever beat it
    @test all(Crafts.orientedbindingrate(; D=0.4, Dr1=0.1, δ1=d, Dr2=0.1, δ2=d, R=2.0) <=
              Crafts.smoluchowskirate(; D=0.4, R=2.0) for d in 0.05:0.05:π)

    # A pair mobility may never exceed the self mobility
    for R in 0.05:0.05:2.0
        @test opnorm(Crafts.rotneprager([R, 0, 0]; ri=0.5, rj=0.5)) <= Crafts.mobility(0.5) + 1e-12
    end

    # Regression: spheres this close are indefinite under the far-field form alone, and used to give
    # negative diffusion constants and negative binding rates.
    overlapping = [[0.0, 0, 0], [0.5774, 0, 0], [0.2887, 0.5, 0], [0.8661, 0.5, 0]]
    rov = fill(0.5774, 4)
    @test minimum(norm(overlapping[a] - overlapping[b]) for a in 1:4 for b in (a + 1):4) < 2rov[1]
    @test isposdef(Symmetric(Crafts.frictiontensor(overlapping, rov)))
    @test all(>(0), Crafts.diffusionconstants(overlapping, rov))

    # The center of diffusion sits at the midpoint by symmetry, and shifts to the larger sphere.
    dimer = [[-1.0, 0, 0], [1.0, 0, 0]]
    @test Crafts.centerofdiffusion(dimer, [0.5, 0.5]) ≈ [0, 0, 0] atol = 1e-12
    @test Crafts.centerofdiffusion(dimer, [0.3, 0.9])[1] > 0

    # Adding particles can only slow a cluster down.
    chain(n) = Crafts.diffusionconstants([[1.0i, 0, 0] for i in 1:n], fill(0.5, n))
    Ds = [chain(n) for n in 1:4]
    @test issorted(first.(Ds); rev=true)
    @test issorted(last.(Ds); rev=true)

    # The hydrodynamic radius is the inradius of each polygon, so bonded particles meet at contact
    # rather than interpenetrating as they would at the circumradius.
    @test Crafts.inradius(UnitTriangle) ≈ 1 / (2sqrt(3))
    @test Crafts.inradius(UnitSquare) ≈ 1 / 2
    @test Crafts.inradius(UnitHexagon) ≈ sqrt(3) / 2
    @test all(s -> Crafts.inradius(s) < Roly.bounding_radius(s), (UnitTriangle, UnitSquare, UnitHexagon))

    systems = (BindingRules([1 3 2 3; 2 1 4 1; 2 2 3 2; 3 1 4 1], UnitTriangle),
               BindingRules([1 1 2 3; 2 1 3 3; 1 2 4 4; 2 2 5 4], UnitSquare),
               BindingRules([1 1 2 4; 2 2 3 5; 3 3 1 6], UnitHexagon))
    for rules in systems
        asys = AssemblySystem(rules, EntropyModel(TreeLike()); maxsize=5, verbose=false)
        net = ReactionNetwork(asys)

        for rxn in net
            p = product(rxn)
            # every fragment must be a physically realisable rigid body
            for h in halves(rxn)
                idx = Crafts.particlesat(p, h)
                @test !isempty(idx)
                @test isposdef(Symmetric(Crafts.frictiontensor(Crafts.spheres(p, idx)...)))
            end
            # the halves partition the particles
            @test sort(vcat(Crafts.particlesat(p, halves(rxn)[1]),
                            Crafts.particlesat(p, halves(rxn)[2]))) == 1:nparticles(p)

            # the broken bond's two sites sit on top of one another
            for e in cut(rxn)
                @test Crafts.siteposition(p, e.src) ≈ Crafts.siteposition(p, e.dst) atol = 1e-8
            end
        end

        # `denom` has a inv(1 - Λ) term. test that Λ cannot reach 1 (it is actually bounded by 1/√2)
        Λ(δ, ξ) = sin(δ / 2)^2 * (ξ + cot(δ / 2)) / (ξ + sin(δ / 2) * cos(δ / 2))
        @test maximum(Λ(δ, ξ)
                      for δ in range(1e-6, π / 2; length=500), ξ in range(1 / sqrt(2), 50; length=500)) ≤ 1 / sqrt(2)

        rates = [orientedbindingrate(rxn) for rxn in net]
        @test all(x -> isfinite(x) && x > 0, rates)
        @test all(x -> isfinite(x) && x > 0, [smoluchowskirate(rxn) for rxn in net])

        # a wider reactive patch can only help
        @test all(orientedbindingrate(rxn; siteradius=1) > orientedbindingrate(rxn; siteradius=0.5) for rxn in net)

        # usable directly as a kernel, and doing so leaves the network detailed balanced
        rate!(net; fwdkernel=orientedbindingrate)
        @test fwdrates(net) ≈ rates
        @test isdetailedbalanced(net)
        @test all(net.active)
    end

    # Regression: the halves of a cut hold every graph vertex of a fragment. A metaparticle has
    # interior vertices that belong to no binding site, and mapping those to particles used to fail.
    squares = BindingRules([1 1 1 1], SymmetricUnitSquare)
    dimer = only(filter(p -> nparticles(p) == 2, polygen(squares; maxsize=2)))
    metarules = BindingRules([1 1 1 1], MetaParticleSpecies(dimer))
    metasys = AssemblySystem(metarules, EntropyModel(TreeLike()); maxsize=3, verbose=false)
    metanet = ReactionNetwork(metasys; fwdkernel=orientedbindingrate)
    @test nreactions(metanet) > 0
    for rxn in metanet
        p = product(rxn)
        @test sort(vcat(Crafts.particlesat(p, halves(rxn)[1]),
                        Crafts.particlesat(p, halves(rxn)[2]))) == 1:nparticles(p)
    end
    @test all(x -> isfinite(x) && x > 0, fwdrates(metanet))
    @test all(x -> isfinite(x) && x > 0, [smoluchowskirate(rxn) for rxn in metanet])
    @test isdetailedbalanced(metanet)

    # Two spheres may touch but never overlap.
    function nooverlap(p)
        xs, rs = Crafts.spheres(p)
        return all(norm(xs[a] - xs[b]) >= rs[a] + rs[b] - 1e-8 for a in eachindex(xs) for b in (a+1):length(xs))
    end
    cubes = BindingRules([1 1 1 1], PolyhedronParticleSpecies(Cube(); colors=fill(1, 6)))
    @test Crafts.inradius(species(cubes, 1)) ≈ 1 / 2
    for (rules, maxsize) in ((systems[1], 5), (systems[2], 5), (systems[3], 5), (cubes, 4), (metarules, 3))
        @test all(nooverlap, structures(AssemblySystem(rules, EntropyModel(TreeLike()); maxsize, verbose=false)))
    end

    # A metaparticle is resolved into the spheres of its underlying particles, so a structure of dominoes
    # diffuses like the structure of squares that occupies the same lattice sites.
    function latticeform(xs)
        pts = [round.(Int, x[1:2]) for x in xs]
        forms = map(Iterators.product((1, -1), (false, true), 0:3)) do (s, t, k)
            qs = map(pts) do (a, b)
                a, b = t ? (b, a) : (a, b)
                for _ in 1:k
                    a, b = -b, a
                end
                return (s * a, b)
            end
            return sort([(a - minimum(first, qs), b - minimum(last, qs)) for (a, b) in qs])
        end
        return minimum(forms)
    end
    squaresys = AssemblySystem(squares, EntropyModel(TreeLike()); maxsize=6, verbose=false)
    squareforms = Dict(latticeform(first(Crafts.spheres(p))) => p for p in structures(squaresys))
    for p in structures(metasys)
        xs, rs = Crafts.spheres(p)
        @test length(xs) == 2nparticles(p)
        @test all(≈(1 / 2), rs)
        @test all(x -> isapprox(x, round.(x); atol=1e-8), xs)
        @test all(length(first(Crafts.spheres(p, [i]))) == 2 for i in 1:nparticles(p))
        @test collect(diffusionconstants(p)) ≈ collect(diffusionconstants(squareforms[latticeform(xs)]))
    end

    # The two fragments of every reaction partition the spheres of the product.
    for rxn in metanet
        p = product(rxn)
        xs, _ = Crafts.spheres(p)
        idxs = [Crafts.particlesat(p, h) for h in halves(rxn)]
        xs1, xs2 = [first(Crafts.spheres(p, idx)) for idx in idxs]
        @test sort(vcat(xs1, xs2)) == sort(xs)
        @test length(xs1) == 2length(idxs[1]) && length(xs2) == 2length(idxs[2])
    end

    # Metaparticles nest, and a metaparticle of two dominoes resolves into four squares.
    dominoes = first(filter(p -> nparticles(p) == 2, polygen(metarules; maxsize=2)))
    nestedrules = BindingRules([MetaParticleSpecies(dominoes)])
    _, rs = Crafts.spheres(Polyform(nestedrules, 1))
    @test length(rs) == 4
    @test all(≈(1 / 2), rs)

    # Wrapping each species as a one-particle metaparticle must reproduce the plain rates. Inert sites
    # have to stay exposed, otherwise contacts through them go unnoticed and extra structures appear.
    for rules in systems
        monomers = [Polyform(rules, i) for i in 1:nspecies(rules)]
        metarules = BindingRules([MetaParticleSpecies(m; exposeinert=true) for m in monomers])
        asys = AssemblySystem(rules, EntropyModel(TreeLike()); maxsize=5, verbose=false)
        msys = AssemblySystem(metarules, EntropyModel(TreeLike()); maxsize=5, verbose=false)
        @test nstructures(asys) == nstructures(msys)
        @test sort([collect(diffusionconstants(p)) for p in structures(asys)]) ≈
              sort([collect(diffusionconstants(p)) for p in structures(msys)])
        for kernel in (orientedbindingrate, smoluchowskirate)
            net = ReactionNetwork(asys; fwdkernel=kernel)
            mnet = ReactionNetwork(msys; fwdkernel=kernel)
            @test nreactions(net) == nreactions(mnet)
            @test sort(fwdrates(net)) ≈ sort(fwdrates(mnet))
        end
    end
end;
