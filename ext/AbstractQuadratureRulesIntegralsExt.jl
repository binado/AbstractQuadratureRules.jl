module AbstractQuadratureRulesIntegralsExt

import AbstractQuadratureRules
import Integrals

function AbstractQuadratureRules.nodes_weights(rule::Integrals.GaussLegendre)
    rule.subintervals == 1 && return (rule.nodes, rule.weights)
    base = Integrals.GaussLegendre(rule.nodes, rule.weights)
    count = rule.subintervals
    T = eltype(rule.nodes)
    h = 2 * one(T) / count
    parts = map(0:(count - 1)) do i
        lo = -one(T) + i * h
        return AbstractQuadratureRules.nodes_weights(base, lo, lo + h)
    end
    return (reduce(vcat, first.(parts)), reduce(vcat, last.(parts)))
end

function AbstractQuadratureRules.nodes_weights(rule::Integrals.QuadratureRule)
    nodes, weights = rule.q(rule.n)
    if !(nodes isa AbstractVector{<:Real}) || !(weights isa AbstractVector{<:Real})
        throw(ArgumentError(
            "Integrals.QuadratureRule must return one-dimensional real node and weight vectors",
        ))
    end
    return (nodes, weights)
end

function AbstractQuadratureRules.as_integrals_algorithm(rule)
    nodes, weights = AbstractQuadratureRules.nodes_weights(rule)
    return Integrals.QuadratureRule(_ -> (nodes, weights); n = length(nodes))
end

end
