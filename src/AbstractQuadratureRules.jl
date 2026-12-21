"""
    AbstractQuadratureRules

Dependency-free interface for fixed-node, one-dimensional quadrature rules on the
reference interval `[-1, 1]`.

Rule providers implement [`nodes_weights`](@ref). Consumers dispatch through
[`nodes_weights`](@ref), so rule types need not subtype [`AbstractQuadratureRule`](@ref).
Optional package extensions connect FastGaussQuadrature.jl, QuadratureRules.jl, and
Integrals.jl to the interface.
"""
module AbstractQuadratureRules

export AbstractQuadratureRule, GaussLegendreRule, nodes_weights

public as_integrals_algorithm, nnodes, nodes, weights

include("interface.jl")
include("gauss_legendre.jl")

end
