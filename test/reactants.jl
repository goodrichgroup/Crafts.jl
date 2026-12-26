@testset "reactants" begin
    squares = BindingRules([1 1 1 1], SymmetricUnitSquare)
    dimer = only(filter(p -> nparticles(p) == 2, polygen(squares; maxsize=2)))
    gridrules = BindingRules([1 1 2 3; 2 1 3 3; 4 1 5 3; 5 1 6 3; 7 1 8 3; 8 1 9 3;
                              1 2 4 4; 2 2 5 4; 3 2 6 4; 4 2 7 4; 5 2 8 4; 6 2 9 4], UnitSquare)
    systems = ((BindingRules([1 3 2 3; 2 1 4 1; 2 2 3 2; 3 1 4 1], UnitTriangle), Inf),
               (gridrules, 9),
               (squares, 5),
               (BindingRules([1 1 1 1], MetaParticleSpecies(dimer)), 3))

    # Each reactant must be the structure that the product forms on the corresponding half.
    for (rules, maxsize) in systems
        asys = AssemblySystem(rules, EntropyModel(TreeLike()); maxsize, verbose=false)
        net = ReactionNetwork(asys)
        @test nreactions(net) > 0
        @test all(net) do rxn
            p = product(rxn)
            return all(zip(reactants(rxn), halves(rxn))) do (r, h)
                g = graphrep(p)[h]
                Crafts.canonize!(g)
                return graphrep(r) == g
            end && sum(nparticles, reactants(rxn)) == nparticles(p)
        end
    end
end;
