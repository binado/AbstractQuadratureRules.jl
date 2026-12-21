using FastGaussQuadrature

@testset "FastGaussQuadrature extension" begin
    @test Base.get_extension(
        AbstractQuadratureRules,
        :AbstractQuadratureRulesFastGaussQuadratureExt,
    ) !==
        nothing

    @test_throws ArgumentError GaussLegendreRule(0)
    @test_throws ArgumentError GaussLegendreRule(-1)

    for n in (1, 2, 5, 32)
        rule = GaussLegendreRule(n)
        x, w = nodes_weights(rule)
        ref_x, ref_w = gausslegendre(n)
        @test x == ref_x
        @test w == ref_w
        @test x === rule.nodes
        @test w === rule.weights
        @test sum(w) ≈ 2
        @test length(rule) == n
        for degree in 0:min(2n - 1, 8)
            expected = isodd(degree) ? 0.0 : 2 / (degree + 1)
            @test sum(wi * xi^degree for (xi, wi) in rule) ≈ expected atol = 1.0e-13
        end
    end

    big_x, big_w = gausslegendre(BigFloat, 5)
    bigrule = GaussLegendreRule(big_x, big_w)
    bx, bw = nodes_weights(bigrule)
    @test bx === big_x
    @test bw === big_w
    @test eltype(bigrule) == Tuple{BigFloat, BigFloat}
    @test sum(bw .* bx.^4) ≈ big(2) / 5 atol = big(1.0e-60)

    generators = (
        (GaussLobattoRule, gausslobatto, 2),
        (GaussRadauRule, gaussradau, 2),
        (GaussChebyshevTRule, gausschebyshevt, 2),
        (GaussChebyshevURule, gausschebyshevu, 2),
        (GaussChebyshevVRule, gausschebyshevv, 2),
        (GaussChebyshevWRule, gausschebyshevw, 2),
        (GaussHermiteRule, gausshermite, 2),
    )
    for (Rule, generator, n) in generators
        rule = Rule(n)
        x, w = nodes_weights(rule)
        ref_x, ref_w = generator(n)
        @test x == ref_x
        @test w == ref_w
        @test x === rule.nodes
        @test w === rule.weights
    end

    ordinary = GaussJacobiRule(3, 0, 0)
    @test measure(ordinary) == JacobiMeasure(0, 0)
    x, w = nodes_weights(ordinary, 2, 5)
    @test sum(w .* x.^2) ≈ 39
    @test_throws ArgumentError nodes_weights(GaussJacobiRule(3, 0, 1), 2, 5)

    jacobi = GaussJacobiRule(3, 0.25, 0.5)
    jx, jw = nodes_weights(jacobi)
    rx, rw = gaussjacobi(3, 0.25, 0.5)
    @test (jx, jw) == (rx, rw)
    @test measure(jacobi) == JacobiMeasure(0.25, 0.5)
    @test GaussJacobiRule(2, 0.25, 0.5).α == 0.25
    @test GaussJacobiRule(2, 0.25, 0.5).β == 0.5

    laguerre = GaussLaguerreRule(3, 0.75)
    lx, lw = nodes_weights(laguerre)
    rlx, rlw = gausslaguerre(3, 0.75)
    @test (lx, lw) == (rlx, rlw)
    @test laguerre.α == 0.75
    @test measure(laguerre) == LaguerreMeasure(0.75)
    @test_throws ArgumentError GaussLobattoRule(0)
    @test_throws ArgumentError GaussRadauRule(-1)
    @test_throws ArgumentError GaussLobattoRule(1)
    @test_throws ArgumentError GaussJacobiRule(0, 0, 0)
    @test_throws ArgumentError GaussLaguerreRule(-1)
end

@testset "Native measures and moments" begin
    for (Rule, α, β, mass, first_moment) in (
            (GaussChebyshevTRule, -1 // 2, -1 // 2, π, 0),
            (GaussChebyshevURule, 1 // 2, 1 // 2, π / 2, 0),
            (GaussChebyshevVRule, -1 // 2, 1 // 2, π, π / 2),
            (GaussChebyshevWRule, 1 // 2, -1 // 2, π, -π / 2),
        )
        rule = Rule(5)
        @test measure(rule) == JacobiMeasure(α, β)
        @test sum(w for (_, w) in rule) ≈ mass
        @test sum(x * w for (x, w) in rule) ≈ first_moment atol = 1.0e-14
    end
    @test sum(x * w for (x, w) in GaussJacobiRule(4, 1.0, 0.0)) ≈ -2 / 3
    @test sum(x * w for (x, w) in GaussLaguerreRule(4, 2.0)) ≈ 6
    @test measure(GaussLaguerreRule(4)) == LaguerreMeasure(0)
    hermite = GaussHermiteRule(8)
    @test measure(hermite) isa HermiteMeasure
    @test domain(hermite) == (-Inf, Inf)
    @test sum(x^2 * w for (x, w) in hermite) ≈ sqrt(π) / 2
end
