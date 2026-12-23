using QuadratureRules

@testset "QuadratureRules extension" begin
    @test Base.get_extension(
        AbstractQuadratureRules,
        :AbstractQuadratureRulesQuadratureRulesExt,
    ) !==
        nothing

    rule = QuadratureRules.RadauLegendreQuadrature(4, :left)
    @test !(rule isa AbstractQuadratureRule)
    unit_nodes = QuadratureRules.nodes(rule)
    @test unit_nodes[begin] == 0
    @test unit_nodes[end] < 1
    @test !isapprox(unit_nodes[begin] + unit_nodes[end], 1)

    @test AbstractQuadratureRules.measure(rule) isa LebesgueMeasure
    x, w = nodes_weights(rule)
    @test x == 2 .* unit_nodes .- 1
    @test w == 2 .* QuadratureRules.weights(rule)
    @test sum(w) ≈ 2
    @test length(x) == QuadratureRules.nnodes(rule)
    for degree in 0:5
        expected = isodd(degree) ? 0.0 : 2 / (degree + 1)
        @test sum(wi * xi^degree for (xi, wi) in zip(x, w)) ≈ expected atol = 1.0e-13
    end

    mapped_nodes, mapped_weights = nodes_weights(rule, 0.0, 2.0)
    @test mapped_nodes == x .+ 1
    @test mapped_weights == w

    @test QuadratureRules.eachindex(rule) ==
        eachindex(unit_nodes, QuadratureRules.weights(rule))
    @test eltype(rule) == Float64
    @test rule(x -> x^2) ≈ 1 / 3
    @test rule == QuadratureRules.RadauLegendreQuadrature(4, :left)
    @test_throws MethodError iterate(rule)
end
