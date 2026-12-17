@testset "resonance rows" begin
    # 0 → 1 2 3 with spins 1/2, 0, 1 and a spin-1/2 parent
    reference = DecayTopology(((1, 2), 3))
    spins = SystemSpins(1, 0, 2; two_h0 = 1)
    lineshape = BreitWigner(1.52, 0.016)
    chain_12 = CascadeDecays.DecayChain(
        reference, spins;
        propagators = ((1, 2) => Propagator(3, lineshape),),
        vertices = (
            ((1, 2), 3) => Vertex(TBD.RecouplingLS((0, 1)), BlattWeisskopf{0}(1.5)),
            (1, 2) => Vertex(TBD.RecouplingLS((4, 1)), BlattWeisskopf{2}(1.5)),
        ),
    )
    chain_31 = CascadeDecays.DecayChain(
        DecayTopology(((3, 1), 2)), spins;
        propagators = ((3, 1) => Propagator(1, lineshape),),
        vertices = (
            ((3, 1), 2) => Vertex(TBD.RecouplingLS((0, 1))),
            (3, 1) => Vertex(TBD.NoRecoupling(2, 1)),
        ),
    )
    model = CascadeDecay(
        (chain_12, chain_31), reference; couplings = (2.0, 3.0im), names = ("L1520_L0L2", "other"),
    )
    context = ModelIOContext()
    context.names[Site(1, (1, 2), :propagator)] = "L1520"

    row, other = resonance_rows(model, context)
    @test row == (;
        chain = "L1520_L0L2", resonance = "L1520", node = (1, 2), j = 3 // 2,
        production = (0, 1 // 2), decay = (2, 1 // 2), lineshape,
        production_ff = BlattWeisskopf{0}(1.5), decay_ff = BlattWeisskopf{2}(1.5),
        coupling = 2.0 + 0.0im,
    )
    @test other.resonance == ""
    @test other.node == (3, 1)
    @test other.decay == TBD.NoRecoupling(2, 1)

    # names and content survive writing and reading
    masses = SystemMasses(0.938, 0.494, 0.1; m0 = 2.3)
    loaded = build_model(document(model; system = masses, context))
    @test first(resonance_rows(loaded)) == row
end
