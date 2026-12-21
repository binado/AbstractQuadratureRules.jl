using AbstractQuadratureRules
using Aqua
using Test

Aqua.test_all(AbstractQuadratureRules)

@testset "AbstractQuadratureRules" begin
    @test isdefined(AbstractQuadratureRules, :AbstractQuadratureRules)
end
