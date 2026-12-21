@testset "Extension environments" begin
    project_root = dirname(@__DIR__)
    julia = Base.julia_cmd()
    active_project = Base.active_project()

    function run_check(project, code; env = nothing)
        script = "using Test\n" * code
        cmd = `$julia --startup-file=no --project=$project -e $script`
        if env !== nothing
            cmd = setenv(cmd, env...)
        end
        return success(pipeline(cmd; stdout = devnull, stderr = devnull))
    end

    @testset "Clean core environment" begin
        mktempdir() do packages_dir
            symlink(project_root, joinpath(packages_dir, "AbstractQuadratureRules"))
            mktempdir() do project_dir
                separator = Sys.iswindows() ? ';' : ':'
                load_path = join([packages_dir, "@stdlib"], separator)
                env = ["JULIA_LOAD_PATH" => load_path]
                code = """
                    using AbstractQuadratureRules
                    using AbstractQuadratureRules: domain, measure
                    @test Base.find_package("FastGaussQuadrature") === nothing
                    @test Base.find_package("Integrals") === nothing
                    @test Base.find_package("QuadratureRules") === nothing
                    rule = AbstractQuadratureRules.GaussLegendreRule([-1.0, 1.0], [1.0, 1.0])
                    @test AbstractQuadratureRules.nodes_weights(rule) == ([-1.0, 1.0], [1.0, 1.0])
                    @test !hasmethod(GaussLegendreRule, Tuple{Int})
                    q = GaussLaguerreRule([2.0], [1.0], 1)
                    @test domain(q) == (0, Inf)
                    @test measure(q) == LaguerreMeasure(1)
                    @test nodes_weights(q) == ([2.0], [1.0])
                    @test !hasmethod(GaussHermiteRule, Tuple{Int})
                """
                @test run_check(project_dir, code; env = env)
            end
        end
    end

    @testset "Provider load orders" begin
        orders = [
            ("FastGaussQuadrature", "AbstractQuadratureRulesFastGaussQuadratureExt"),
            ("Integrals", "AbstractQuadratureRulesIntegralsExt"),
            ("QuadratureRules", "AbstractQuadratureRulesQuadratureRulesExt"),
        ]
        for (provider, extension) in orders
            for script in (
                    "using $provider\nusing AbstractQuadratureRules\n",
                    "using AbstractQuadratureRules\nusing $provider\n",
                )
                code = script *
                    "@test Base.get_extension(AbstractQuadratureRules, :$extension) !== nothing\n"
                @test run_check(active_project, code)
            end
        end

        for script in (
                "using FastGaussQuadrature, Integrals, QuadratureRules, AbstractQuadratureRules\n",
                "using AbstractQuadratureRules, FastGaussQuadrature, Integrals, QuadratureRules\n",
            )
            code = script *
                """
                @test Base.get_extension(AbstractQuadratureRules, :AbstractQuadratureRulesFastGaussQuadratureExt) !== nothing
                @test Base.get_extension(AbstractQuadratureRules, :AbstractQuadratureRulesIntegralsExt) !== nothing
                @test Base.get_extension(AbstractQuadratureRules, :AbstractQuadratureRulesQuadratureRulesExt) !== nothing
                rule = AbstractQuadratureRules.GaussLegendreRule(4)
                _, weights = AbstractQuadratureRules.nodes_weights(rule)
                @test sum(weights) ≈ 2
            """
            @test run_check(active_project, code)
        end
    end
end
