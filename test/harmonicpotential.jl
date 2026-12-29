@testset "harmonicpotential" begin
    rng = MersenneTwister(20261119)
    dtot(D) = D * (D + 1) ÷ 2

    randpose(::Val{2}) = Pose(SVector{2}(randn(rng, 2)), Angle2d(2π * rand(rng)))
    randpose(::Val{3}) = Pose(SVector{3}(randn(rng, 3)), RotXYZ(2π .* rand(rng, 3)...))

    function randspd(n)
        A = randn(rng, n, n)
        return A * A' + n * I
    end
    exchangesymmetric(n) = HarmonicPotential(randspd(n); symmetrize=true).H

    chain = BindingRules([1 1 2 3; 2 1 3 3; 3 1 4 3], UnitSquare)
    ring = BindingRules([1 1 2 3; 2 2 3 4; 3 3 4 1; 4 4 1 2], UnitSquare)
    hexagon = BindingRules([1 2 2 3; 1 3 2 2], UnitTriangle)

    spring2d = RigidSpringPotential(0.6; k=120.0)
    spring3d = RigidSpringPotential(0.5, 0.1; k=400.0)
    solvers = (COMLaplace(), TetheredLaplace(), MeanField(), TreeLike())

    @testset "coordinates in $(D)d" for D in (2, 3)
        # The coordinates agree to first order with the displacements used by the Laplace solvers.
        coordinates(ξ) = Crafts._relativecoordinates(Crafts._bondposes(Val(D), ξ)...)
        @test ForwardDiff.jacobian(coordinates, zeros(dtot(D))) ≈ I atol = 1e-12

        H = exchangesymmetric(dtot(D))
        @test HarmonicPotential(HarmonicPotential(H); d=D).H ≈ H rtol = 1e-10
    end

    @testset "energy in $(D)d" for D in (2, 3)
        hp = HarmonicPotential(exchangesymmetric(dtot(D)))
        p1, p2, g = randpose(Val(D)), randpose(Val(D)), randpose(Val(D))
        bonded = Pose(p1.x, p1.psi * Roly.standard_rotation(Float64, Val(D)))

        @test hp(p1, p2) ≈ hp(p2, p1)
        @test hp(g * p1, g * p2) ≈ hp(p1, p2)
        @test hp(p1, bonded) ≈ 0 atol = 1e-12
    end

    @testset "bond volume in $(D)d" for D in (2, 3)
        H = exchangesymmetric(dtot(D))
        hp = HarmonicPotential(H)
        generic(p1, p2, c1, c2) = hp(p1, p2, c1, c2)

        @test logbondvolume(hp) ≈ dtot(D) / 2 * log(2π) - logdet(H) / 2
        @test logbondvolume(generic; d=D) ≈ logbondvolume(hp)
        @test_throws ArgumentError logbondvolume(hp; d=5 - D)
    end

    @testset "Hessian of a potential" begin
        V(ξ) = spring3d(Crafts._bondposes(Val(3), ξ)...)
        generic(p1, p2, c1, c2) = spring3d(p1, p2)
        hp = HarmonicPotential(spring3d; d=3)

        @test hp.H ≈ ForwardDiff.hessian(V, zeros(6)) rtol = 1e-12
        @test HarmonicPotential(generic; d=3).H ≈ hp.H
    end

    # The Hessian of a dimer in the displacement of its second particle is the bond Hessian in the particle frame.
    @testset "particle frame in $(D)d" for (D, rules, spring) in ((2, ring, spring2d), (3, hexagon, spring3d))
        n = dtot(D)
        system = AssemblySystem(rules, EntropyModel(TreeLike(); embed3d=D == 3); maxsize=2, verbose=false)
        dimers = filter(s -> nparticles(s) == 2, structures(system))
        @test !isempty(dimers)

        for dimer in dimers
            (p1, s1), (p2, s2) = only(bonds(dimer))
            sitepose(p, s) = bindingsite(species(rules, dimer.particles[p].speciesindex), s).pose
            siteposes = (sitepose(p1, s1), sitepose(p2, s2))

            # `hessian` uses the axes of the lab frame, which are rotated here to those of the first particle.
            block = (n * (p2 - 1) + 1):(n * p2)
            R = D == 3 ? Pose{3}(dimer.particles[p1].pose).psi : dimer.particles[p1].pose.psi
            B = D == 3 ? cat(R, R; dims=(1, 2)) : cat(R, 1; dims=(1, 2))
            H = B' * hessian(spring, dimer; embed3d=D == 3)[block, block] * B

            Hsite = HarmonicPotential(spring; d=D).H
            @test !(H ≈ Hsite)
            @test HarmonicPotential(H; siteposes).H ≈ Hsite rtol = 1e-8
        end
        @test_throws ArgumentError HarmonicPotential(exchangesymmetric(3);
                                                     siteposes=(randpose(Val(3)), randpose(Val(3))))
    end

    # Laplace's method gives the same result for a potential and for the harmonic bond with its Hessian.
    # `RigidSpringPotential` has closed forms for `TreeLike` and `MeanField`, which this also compares with the
    # expansion.
    @testset "rigid springs in 2d" begin
        hp = HarmonicPotential(spring2d; d=2)
        @test logbondvolume(hp) ≈ logbondvolume(spring2d)

        for rules in (chain, ring), solver in solvers
            Ωs(p) = partitionfunctions(AssemblySystem(rules, EntropyModel(p, solver); maxsize=4, verbose=false))
            @test Ωs(hp) ≈ Ωs(spring2d) rtol = 1e-8
        end
    end

    @testset "rigid springs in 3d" begin
        hp = HarmonicPotential(spring3d; d=3)
        system(p, solver) = AssemblySystem(hexagon, EntropyModel(p, solver; embed3d=true); verbose=false)
        @test any(s -> nbonds(s) == nparticles(s), structures(system(hp, COMLaplace())))

        for solver in solvers
            @test partitionfunctions(system(hp, solver)) ≈ partitionfunctions(system(spring3d, solver)) rtol = 1e-8
        end
    end

    # The function has anisotropic translational stiffness and anharmonic terms, so it is not a rigid spring.
    @testset "anisotropic function in $(D)d" for (D, rules, spring) in ((2, ring, spring2d), (3, hexagon, spring3d))
        normal(p, q) = (p.psi' * (q.x - p.x))[end]
        function f(p1, p2, c1, c2)
            anisotropic = 300.0 * (normal(p1, p2)^2 + normal(p2, p1)^2)
            anharmonic = 50.0 * sum(abs2, p2.x - p1.x)^2
            return spring(p1, p2) + anisotropic + anharmonic
        end

        hp = HarmonicPotential(f; d=D)
        @test !(hp.H[1:D, 1:D] ≈ hp.H[1, 1] * I)
        @test logbondvolume(hp) ≈ logbondvolume(f; d=D)

        for solver in solvers
            model(p) = EntropyModel(p, solver; embed3d=D == 3)
            Ωs(p) = partitionfunctions(AssemblySystem(rules, model(p); maxsize=6, verbose=false))
            @test Ωs(hp) ≈ Ωs(f) rtol = 1e-8
        end
    end

    @testset "general Hessian" begin
        H = exchangesymmetric(6)
        model(H) = EntropyModel(HarmonicPotential(H), COMLaplace(); embed3d=true)
        Ωs(H) = partitionfunctions(AssemblySystem(hexagon, model(H); verbose=false))

        Ω = Ωs(H)
        @test all(isfinite, Ω)
        @test all(>(0), Ω)
        # A stiffer bond has a smaller partition function.
        @test all(Ωs(4H) .<= Ω)
    end

    @testset "exchange symmetry in $(D)d" for D in (2, 3)
        H = randspd(dtot(D))
        J = Crafts._exchangejacobian(Val(D), Float64)
        @test J' * J ≈ I
        @test !(H ≈ J' * H * J)
        @test_throws ArgumentError HarmonicPotential(H)

        Hs = HarmonicPotential(H; symmetrize=true).H
        @test Hs ≈ (H + J' * H * J) / 2
        @test HarmonicPotential(Hs).H ≈ Hs
    end

    @testset "exchange symmetry of a function" begin
        # Exchanging the sites in 2D keeps Δx and reverses the sign of φ, so a product of the two is not symmetric.
        coupling(p1, p2) = 30.0 * prod(Crafts._relativecoordinates(p1, p2)[2:3])
        skewed(p1, p2, c1, c2) = spring2d(p1, p2) + coupling(p1, p2)

        @test_throws ArgumentError HarmonicPotential(skewed; d=2)
        @test HarmonicPotential(skewed; d=2, symmetrize=true) isa HarmonicPotential
    end

    @testset "invalid Hessians" begin
        @test_throws ArgumentError HarmonicPotential(randspd(4))
        @test_throws ArgumentError HarmonicPotential(randspd(6) + triu(ones(6, 6), 1))
        @test_throws ArgumentError HarmonicPotential(-exchangesymmetric(6))
    end

    @testset "dimension mismatch" begin
        hp2d = HarmonicPotential(exchangesymmetric(3))
        hp3d = HarmonicPotential(exchangesymmetric(6))
        @test_throws ArgumentError AssemblySystem(chain, EntropyModel(hp3d, TreeLike()))
        @test_throws ArgumentError AssemblySystem(hexagon, EntropyModel(hp2d, TreeLike(); embed3d=true))
    end
end;
