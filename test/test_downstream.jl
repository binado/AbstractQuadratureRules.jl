module BackgroundCosmologyConsumer

    using AbstractQuadratureRules: nodes_weights

    function integrate_scalar(f, rule, a, b)
        nodes, weights = nodes_weights(rule, a, b)
        return sum(weights .* f.(nodes))
    end

end

module GWBackgroundConsumer

    using AbstractQuadratureRules: nodes_weights

    function integrate_sky(f, rule)
        nodes, weights = nodes_weights(rule, -1.0, 1.0)
        return sum(weights .* f.(nodes))
    end

end

@testset "Independent downstream consumers" begin
    @test_throws ArgumentError GWBackgroundConsumer.integrate_sky(
        identity,
        GaussHermiteRule(4),
    )
    @test GWBackgroundConsumer.integrate_sky(one, ShiftedMidpoint()) ≈ 2
    rule = QuadratureRules.RadauLegendreQuadrature(5, :left)
    f(x) = x^2
    expected = 2 / 3
    @test BackgroundCosmologyConsumer.integrate_scalar(f, rule, -1.0, 1.0) ≈ expected
    @test GWBackgroundConsumer.integrate_sky(f, rule) ≈ expected
    @test BackgroundCosmologyConsumer.integrate_scalar(f, rule, -1.0, 1.0) ==
        GWBackgroundConsumer.integrate_sky(f, rule)
end
