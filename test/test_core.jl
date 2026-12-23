@testset "Public API" begin
    expected_exports = Set([
        :AbstractQuadratureRule,
        :AbstractQuadratureRules,
        :GaussLegendreRule,
        :nodes_weights,
        :AbstractMeasure,
        :LebesgueMeasure,
        :JacobiMeasure,
        :LaguerreMeasure,
        :HermiteMeasure,
        :GaussLobattoRule,
        :GaussRadauRule,
        :GaussChebyshevTRule,
        :GaussChebyshevURule,
        :GaussChebyshevVRule,
        :GaussChebyshevWRule,
        :GaussJacobiRule,
        :GaussLaguerreRule,
        :GaussHermiteRule,
    ])
    @test Set(filter(
        n -> Base.isexported(AbstractQuadratureRules, n),
        names(AbstractQuadratureRules),
    )) ==
        expected_exports
    @test Base.ispublic(AbstractQuadratureRules, :affine_map)
    @test Base.ispublic(AbstractQuadratureRules, :nodes)
    @test Base.ispublic(AbstractQuadratureRules, :weights)
    @test Base.ispublic(AbstractQuadratureRules, :nnodes)
    @test Base.ispublic(AbstractQuadratureRules, :as_integrals_algorithm)
end

@testset "Two-point reference rule" begin
    rule = TwoPoint()
    x, w = nodes_weights(rule)
    @test x == [-inv(sqrt(3.0)), inv(sqrt(3.0))]
    @test w == [1.0, 1.0]
    @test sum(w) ≈ 2
    @test sum(w .* x.^2) ≈ 2 / 3
    @test sum(wi * xi^2 for (xi, wi) in rule) ≈ 2 / 3

    @test AbstractQuadratureRules.nodes(rule) == x
    @test AbstractQuadratureRules.weights(rule) == w
    @test AbstractQuadratureRules.nnodes(rule) == 2
    @test length(rule) == 2
    @test eachindex(rule) == eachindex(x, w)
    @test collect(eachindex(rule)) == [1, 2]
    @test rule[1] == (x[1], w[1])
    @test rule[end] == (x[end], w[end])
    @test collect(rule) == [(x[1], w[1]), (x[2], w[2])]
    @test Base.IteratorEltype(typeof(rule)) == Base.EltypeUnknown()
    @test collect(rule) isa Vector{Tuple{Float64, Float64}}
end

@testset "Affine rescaling" begin
    rule = TwoPoint()
    u, v = nodes_weights(rule, 0.0, 2.0)
    @test u ≈ [1 - inv(sqrt(3.0)), 1 + inv(sqrt(3.0))]
    @test v == [1.0, 1.0]
    @test sum(v .* u.^2) ≈ 8 / 3

    u2, v2 = nodes_weights(rule, 1.0, 3.0)
    @test sum(v2 .* u2.^2) ≈ 26 / 3

    ur, vr = nodes_weights(rule, 2.0, 0.0)
    @test ur ≈ [1 + inv(sqrt(3.0)), 1 - inv(sqrt(3.0))]
    @test vr == [-1.0, -1.0]
    @test sum(vr .* ur.^2) ≈ -8 / 3

    uz, vz = nodes_weights(rule, 1.5, 1.5)
    @test uz == [1.5, 1.5]
    @test vz == [0.0, 0.0]
    @test sum(vz .* uz.^2) == 0
end

@testset "Materialized rules and precision" begin
    floats = GaussLegendreRule([-1.0, 1.0], [1.0, 1.0])
    x, w = nodes_weights(floats)
    @test x === floats.nodes
    @test w === floats.weights
    @test eltype(floats) == Tuple{Float64, Float64}
    @test Base.IteratorEltype(typeof(floats)) == Base.HasEltype()
    @test collect(floats) == [(-1.0, 1.0), (1.0, 1.0)]

    bigx = BigFloat[-inv(sqrt(big(3))), inv(sqrt(big(3)))]
    bigw = BigFloat[1, 1]
    bigrule = GaussLegendreRule(bigx, bigw)
    bx, bw = nodes_weights(bigrule)
    @test bx === bigx
    @test bw === bigw
    @test eltype(bigrule) == Tuple{BigFloat, BigFloat}
    @test sum(bw .* bx.^2) ≈ big(2) / 3 atol = big(1.0e-60)
    @test sum(bw) == 2
    ub, vb = nodes_weights(bigrule, big(0), big(2))
    @test eltype(ub) == BigFloat
    @test eltype(vb) == BigFloat
    @test sum(vb .* ub.^2) ≈ big(8) / 3 atol = big(1.0e-60)

    mixed = GaussLegendreRule(Float32[-1, 0, 1], BigFloat[1, 2, 1])
    @test eltype(mixed) == Tuple{Float32, BigFloat}
    @test Base.IteratorEltype(typeof(mixed)) == Base.HasEltype()
    mx, mw = nodes_weights(mixed)
    @test mx === mixed.nodes
    @test mw === mixed.weights
    pairs = collect(mixed)
    @test pairs isa Vector{Tuple{Float32, BigFloat}}
    @test pairs == [(Float32(-1), big(1)), (Float32(0), big(2)), (Float32(1), big(1))]
end

@testset "Non-Real number elements" begin
    @test TracedLikeNumber <: Number
    @test !(TracedLikeNumber <: Real)

    nodes = [TracedLikeNumber(-1.0), TracedLikeNumber(1.0)]
    weights = [TracedLikeNumber(1.0), TracedLikeNumber(1.0)]
    rule = GaussLegendreRule(nodes, weights)
    x, w = nodes_weights(rule)
    @test x === nodes
    @test w === weights
    @test eltype(rule) == Tuple{TracedLikeNumber, TracedLikeNumber}
    @test Base.IteratorEltype(typeof(rule)) == Base.HasEltype()
    @test collect(rule) == [(nodes[1], weights[1]), (nodes[2], weights[2])]
end

@testset "Collection extraction counts" begin
    rule = CountingRule(0)
    @test length(rule) == 3
    @test rule.extractions == 1
    @test collect(rule) == [(-1.0, 1 / 3), (0.0, 4 / 3), (1.0, 1 / 3)]
    @test rule.extractions == 2

    iterating = CountingRule(0)
    @test sum(wi * xi^2 for (xi, wi) in iterating) ≈ 2 / 3
    @test iterating.extractions == 1

    manual = CountingRule(0)
    first_item, state = iterate(manual)
    @test first_item == (-1.0, 1 / 3)
    @test manual.extractions == 1
    second_item, state = iterate(manual, state)
    @test second_item == (0.0, 4 / 3)
    third_item, state = iterate(manual, state)
    @test third_item == (1.0, 1 / 3)
    @test iterate(manual, state) === nothing
    @test manual.extractions == 1
end

struct ShiftedMidpoint end
AbstractQuadratureRules.measure(::ShiftedMidpoint) = LebesgueMeasure()
AbstractQuadratureRules.domain(::ShiftedMidpoint) = (2, 5)
AbstractQuadratureRules.nodes_weights(::ShiftedMidpoint) = ([3.5], [3.0])

struct UnboundedRule end
AbstractQuadratureRules.measure(::UnboundedRule) = LebesgueMeasure()
AbstractQuadratureRules.domain(::UnboundedRule) = (-Inf, Inf)

struct UndeclaredMeasureRule <: AbstractQuadratureRule end
AbstractQuadratureRules.nodes_weights(::UndeclaredMeasureRule) = ([0.0], [2.0])

@testset "A rule without a measure is rejected" begin
    rule = UndeclaredMeasureRule()
    @test_throws MethodError measure(rule)
    @test_throws MethodError domain(rule)
    @test_throws MethodError nodes_weights(rule, 0.0, 1.0)
end

@testset "Native domains and measures" begin
    @test domain(LebesgueMeasure()) == (-1, 1)
    @test domain(JacobiMeasure(1, 2)) == (-1, 1)
    @test domain(LaguerreMeasure(1)) == (0, Inf)
    @test domain(HermiteMeasure()) == (-Inf, Inf)
    @test domain(TwoPoint()) == (-1, 1)
    @test measure(TwoPoint()) isa LebesgueMeasure
    rule = ShiftedMidpoint()
    @test measure(rule) isa LebesgueMeasure
    for Rule in (GaussLegendreRule, GaussLobattoRule, GaussRadauRule)
        @test measure(Rule([0.0], [2.0])) isa LebesgueMeasure
    end
    @test nodes_weights(rule, 0, 6) == ([3.0], [6.0])
    @test nodes_weights(rule, 6, 0) == ([3.0], [-6.0])
    @test nodes_weights(rule, 3, 3) == ([3.0], [0.0])
    @test_throws ArgumentError nodes_weights(UnboundedRule(), 0, 1)
    @test_throws ArgumentError nodes_weights(GaussChebyshevTRule([0.0], [Float64(π)]), 0, 1)
end

function mapped_sum(f, rule, a, b)
    x, w = nodes_weights(rule)
    shift, scale = AbstractQuadratureRules.affine_map(rule, a, b)
    total = zero(scale)
    for i in eachindex(x, w)
        total += w[i] * f(shift + scale * x[i])
    end
    return scale * total
end

mapped_allocations(rule) = @allocated mapped_sum(abs2, rule, 0.5, 2.0)

@testset "Affine map" begin
    affine_map = AbstractQuadratureRules.affine_map
    @test affine_map(TwoPoint(), 1.0, 3.0) == (2.0, 1.0)
    @test affine_map(TwoPoint(), 3.0, 1.0) == (2.0, -1.0)
    # A native domain other than [-1, 1].
    @test affine_map(ShiftedMidpoint(), 0.0, 6.0) == (-4.0, 2.0)
    @test mapped_sum(identity, ShiftedMidpoint(), 0.0, 6.0) == 18.0

    rule = GaussLegendreRule([-inv(sqrt(3.0)), inv(sqrt(3.0))], [1.0, 1.0])
    u, v = nodes_weights(rule, 0.5, 2.0)
    @test mapped_sum(abs2, rule, 0.5, 2.0) ≈ sum(v .* u.^2)
    mapped_allocations(rule)
    @test mapped_allocations(rule) == 0

    @test eltype(affine_map(rule, big(0.0), big(2.0))) == BigFloat
    @test_throws ArgumentError affine_map(GaussHermiteRule([0.0], [1.0]), 0, 1)
    @test_throws ArgumentError affine_map(UnboundedRule(), 0, 1)
end

@testset "Measure and parametric rule validation" begin
    @test_throws ArgumentError JacobiMeasure(-1, 0)
    @test_throws ArgumentError JacobiMeasure(0, -2.5)
    @test_throws ArgumentError LaguerreMeasure(-1)
    @test JacobiMeasure(-1 // 2, 0.0) isa JacobiMeasure
    @test_throws ArgumentError GaussJacobiRule([0.0], [1.0], -1, 0)
    @test_throws ArgumentError GaussLaguerreRule([0.0], [1.0], -1)
    @test GaussJacobiRule([0.0], [1.0], 0, 0) isa GaussJacobiRule
end
