using Integrals

@testset "Integrals extension" begin
    @test Base.get_extension(
        AbstractQuadratureRules,
        :AbstractQuadratureRulesIntegralsExt,
    ) !==
        nothing

    @testset "GaussLegendre extraction" begin
        base_nodes, base_weights = gausslegendre(3)
        rule = Integrals.GaussLegendre(base_nodes, base_weights)
        x, w = nodes_weights(rule)
        @test AbstractQuadratureRules.measure(rule) isa LebesgueMeasure
        @test x === rule.nodes
        @test w === rule.weights

        composite = Integrals.GaussLegendre(base_nodes, base_weights, 3)
        xc, wc = nodes_weights(composite)
        @test length(xc) == 3 * length(base_nodes)
        @test sum(wc) ≈ 2
        @test issorted(xc)
        h = 2 / 3
        expected_nodes = vcat([
            (-1 + (s - 1) * h) .+ (h / 2) .* (base_nodes .+ 1)
            for s in 1:3
        ]...)
        expected_weights = vcat([(h / 2) .* base_weights for _ in 1:3]...)
        @test xc ≈ expected_nodes
        @test wc ≈ expected_weights
        for degree in 0:5
            expected = isodd(degree) ? 0.0 : 2 / (degree + 1)
            @test sum(wc .* xc.^degree) ≈ expected atol = 1.0e-13
        end
    end

    @testset "QuadratureRule generator" begin
        calls = Ref(0)
        function generator(n)
            calls[] += 1
            return ([-1.0, 1.0], [1.0, 1.0])
        end
        rule = Integrals.QuadratureRule(generator; n = 2)
        x, w = nodes_weights(rule)
        @test calls[] == 1
        @test x == [-1.0, 1.0]
        @test w == [1.0, 1.0]
        @test AbstractQuadratureRules.nnodes(rule) == 2
        @test calls[] == 2
        nodes_weights(rule)
        @test calls[] == 3

        bad_nodes = Integrals.QuadratureRule(_ -> ([[-1.0, 1.0]], [1.0]); n = 1)
        @test_throws ArgumentError nodes_weights(bad_nodes)
        bad_weights = Integrals.QuadratureRule(_ -> ([-1.0], [[1.0]]); n = 1)
        @test_throws ArgumentError nodes_weights(bad_weights)
    end

    @testset "SciML adapter" begin
        rule = TwoPoint()
        alg = AbstractQuadratureRules.as_integrals_algorithm(rule)
        @test alg isa Integrals.QuadratureRule

        prob = IntegralProblem((x, p) -> x^2, (0.0, 2.0))
        sol = solve(prob, alg)
        @test sol.u ≈ 8 / 3

        jacobi = AbstractQuadratureRules.as_integrals_algorithm(GaussJacobiRule(
            3,
            0.0,
            0.0,
        ))
        @test solve(prob, jacobi).u ≈ 8 / 3

        native = AbstractQuadratureRules.as_integrals_algorithm(ShiftedMidpoint())
        linear = IntegralProblem((x, p) -> x, (1.0, 5.0))
        @test solve(linear, native).u ≈ 12
        for unsupported in (GaussChebyshevTRule(4), GaussHermiteRule(4), UnboundedRule())
            @test_throws ArgumentError AbstractQuadratureRules.as_integrals_algorithm(
                unsupported,
            )
        end

        shifted = IntegralProblem((x, p) -> x^2, (1.0, 3.0))
        @test solve(shifted, alg).u ≈ 26 / 3

        parameterized = IntegralProblem((x, p) -> p * x^2, (0.0, 2.0), 3.0)
        @test solve(parameterized, alg).u ≈ 8.0

        counting = CountingRule(0)
        counting_alg = AbstractQuadratureRules.as_integrals_algorithm(counting)
        @test counting.extractions == 1
        @test solve(prob, counting_alg).u ≈ 8 / 3
        @test counting.extractions == 1

        foreign = QuadratureRules.RadauLegendreQuadrature(3, :left)
        foreign_alg = AbstractQuadratureRules.as_integrals_algorithm(foreign)
        @test solve(prob, foreign_alg).u ≈ 8 / 3
    end
end
