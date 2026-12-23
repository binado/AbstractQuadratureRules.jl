using AbstractQuadratureRules
using AbstractQuadratureRules: domain, measure
using Aqua
using Test

struct TwoPoint <: AbstractQuadratureRule end

AbstractQuadratureRules.measure(::TwoPoint) = LebesgueMeasure()

function AbstractQuadratureRules.nodes_weights(::TwoPoint)
    x = inv(sqrt(3.0))
    return ([-x, x], [1.0, 1.0])
end

mutable struct CountingRule <: AbstractQuadratureRule
    extractions::Int
end

AbstractQuadratureRules.measure(::CountingRule) = LebesgueMeasure()

struct TracedLikeNumber <: Number
    value::Float64
end

Base.:(==)(a::TracedLikeNumber, b::TracedLikeNumber) = a.value == b.value

function AbstractQuadratureRules.nodes_weights(rule::CountingRule)
    rule.extractions += 1
    return ([-1.0, 0.0, 1.0], [1 / 3, 4 / 3, 1 / 3])
end

@testset "AbstractQuadratureRules" begin
    @testset "Aqua" begin
        Aqua.test_all(AbstractQuadratureRules)
    end

    include("test_core.jl")
    include("test_fastgaussquadrature.jl")
    include("test_quadraturerules.jl")
    include("test_integrals.jl")
    include("test_downstream.jl")
    include("test_environments.jl")
end
