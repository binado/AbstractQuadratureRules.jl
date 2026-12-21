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
struct GaussLegendreRule{X <: AbstractVector{<:Number}, W <: AbstractVector{<:Number}} <:
    AbstractQuadratureRule
    nodes::X
    weights::W
end

nodes_weights(rule::GaussLegendreRule) = (rule.nodes, rule.weights)

Base.eltype(::Type{<:GaussLegendreRule{X, W}}) where {X, W} = Tuple{eltype(X), eltype(W)}

Base.IteratorEltype(::Type{<:GaussLegendreRule}) = Base.HasEltype()
