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
end
