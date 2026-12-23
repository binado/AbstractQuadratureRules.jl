const NumberVector = AbstractVector{<:Number}

abstract type AbstractGaussRule{X, W} <: AbstractQuadratureRule end

nodes_weights(r::AbstractGaussRule) = (r.nodes, r.weights)
Base.eltype(::Type{<:AbstractGaussRule{X, W}}) where {X, W} = Tuple{eltype(X), eltype(W)}
Base.IteratorEltype(::Type{<:AbstractGaussRule}) = Base.HasEltype()

macro fixed_gauss_rule(name)
    return esc(
        quote
            Base.@__doc__ struct $name{X <: NumberVector, W <: NumberVector} <:
                AbstractGaussRule{X, W}
                nodes::X
                weights::W
            end
        end,
    )
end

"""
    GaussLegendreRule(nodes, weights)
    GaussLegendreRule(n::Integer)

A materialized fixed-node Gauss–Legendre rule on the reference interval `[-1, 1]`.

The two-vector constructor stores `nodes` and `weights` directly and works without any
numerical provider. The vectors are returned as stored, so the rule reuses them on every
call. Element types need only be `Number`, so traced or wrapper number types that are not
subtypes of `Real` can be stored.

The integer-order constructor, where `n` counts nodes, requires FastGaussQuadrature.jl to
be loaded so that the package extension is active. The canonical pair is generated once
when the rule is constructed and then reused.

# Examples

```julia
using AbstractQuadratureRules, FastGaussQuadrature

rule = GaussLegendreRule(32)
x, w = nodes_weights(rule)
u, v = nodes_weights(rule, 0.0, 1.0)
```
"""
@fixed_gauss_rule GaussLegendreRule

"""
    GaussLobattoRule(nodes, weights)
    GaussLobattoRule(n::Integer)

Gauss–Lobatto rule for the ordinary integral on `[-1, 1]`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussLobattoRule

"""
    GaussRadauRule(nodes, weights)
    GaussRadauRule(n::Integer)

Gauss–Radau rule for the ordinary integral on `[-1, 1]`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussRadauRule

"""
    GaussChebyshevTRule(nodes, weights)
    GaussChebyshevTRule(n::Integer)

Gauss–Chebyshev rule of the first kind with weight `(1-x^2)^(-1/2)`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussChebyshevTRule

"""
    GaussChebyshevURule(nodes, weights)
    GaussChebyshevURule(n::Integer)

Gauss–Chebyshev rule of the second kind with weight `(1-x^2)^(1/2)`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussChebyshevURule

"""
    GaussChebyshevVRule(nodes, weights)
    GaussChebyshevVRule(n::Integer)

Gauss–Chebyshev rule of the third kind with weight `sqrt((1+x)/(1-x))`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussChebyshevVRule

"""
    GaussChebyshevWRule(nodes, weights)
    GaussChebyshevWRule(n::Integer)

Gauss–Chebyshev rule of the fourth kind with weight `sqrt((1-x)/(1+x))`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussChebyshevWRule

"""
    GaussHermiteRule(nodes, weights)
    GaussHermiteRule(n::Integer)

Gauss–Hermite rule for weight `exp(-x^2)` on `(-Inf, Inf)`.
The order constructor requires FastGaussQuadrature.jl.
"""
@fixed_gauss_rule GaussHermiteRule

"""
    GaussJacobiRule(nodes, weights, α, β)
    GaussJacobiRule(n::Integer, α, β)

Gauss–Jacobi rule for the weight `(1-x)^α (1+x)^β` on `[-1, 1]`.
The order constructor requires FastGaussQuadrature.jl.
"""
struct GaussJacobiRule{X <: NumberVector, W <: NumberVector, A, B} <:
    AbstractGaussRule{X, W}
    nodes::X
    weights::W
    α::A
    β::B

    function GaussJacobiRule(nodes::X, weights::W, α::A, β::B) where {X <:
        NumberVector, W <: NumberVector, A, B}
        _check_exponents(α, β)
        return new{X, W, A, B}(nodes, weights, α, β)
    end
end

"""
    GaussLaguerreRule(nodes, weights, α)
    GaussLaguerreRule(n::Integer, α=0)

Gauss–Laguerre rule for the weight `x^α exp(-x)` on `[0, Inf)`.
The order constructor requires FastGaussQuadrature.jl.
"""
struct GaussLaguerreRule{X <: NumberVector, W <: NumberVector, A} <: AbstractGaussRule{X, W}
    nodes::X
    weights::W
    α::A

    function GaussLaguerreRule(nodes::X, weights::W, α::A) where {X <: NumberVector, W <:
        NumberVector, A}
        _check_exponents(α)
        return new{X, W, A}(nodes, weights, α)
    end
end

measure(::Union{GaussLegendreRule, GaussLobattoRule, GaussRadauRule}) = LebesgueMeasure()
measure(::GaussChebyshevTRule) = JacobiMeasure(-1 // 2, -1 // 2)
measure(::GaussChebyshevURule) = JacobiMeasure(1 // 2, 1 // 2)
measure(::GaussChebyshevVRule) = JacobiMeasure(-1 // 2, 1 // 2)
measure(::GaussChebyshevWRule) = JacobiMeasure(1 // 2, -1 // 2)
measure(r::GaussJacobiRule) = JacobiMeasure(r.α, r.β)
measure(r::GaussLaguerreRule) = LaguerreMeasure(r.α)
measure(::GaussHermiteRule) = HermiteMeasure()
