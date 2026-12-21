"""
    AbstractQuadratureRule

Abstract supertype for fixed-node quadrature rules on the reference interval `[-1, 1]`.

Subtyping opts into the collection methods `length`, `eachindex`, indexing with
`rule[i]`, and iteration yielding `(node, weight)` pairs. Providers implement
[`nodes_weights`](@ref) and must return the same nodes and weights on every call for a
fixed rule. The vectors are treated as read-only by consumers and may be borrowed.

Rules are not restricted to positive weights. A consumer that needs nonnegative weights,
for example to take square roots, must enforce that itself. Rules with endpoint nodes may
also be unsuitable for a particular integrand.
"""
abstract type AbstractQuadratureRule end

"""
    nodes_weights(rule) -> (nodes, weights)
    nodes_weights(rule, a, b) -> (nodes, weights)

Return the nodes and weights of `rule` as a pair of nonempty, equally indexed numeric
vectors, whose elements need only be `Number` (not necessarily `Real`).
The pair represents the ordinary integral on the reference interval `[-1, 1]` with respect
to `dx`, so a constant-exact rule has weights summing to `2` up to roundoff. It is an
integral, not a probability average. Rules for other weight functions need an explicit
conversion.

The returned vectors preserve node order and numerical precision. They may be borrowed,
so consumers must treat them as read-only. A fixed rule represents the same nodes and
weights on every call; providers should cache expensive construction. Implementations
should not rescan the vectors on every evaluation.

The three-argument form maps the canonical rule onto `[a, b]` by the affine transformation
with `h = (b - a) / 2`, returning `(a .+ h .* (x .+ 1), h .* w)`. Reversed bounds produce a
signed integral, and zero width produces zero weights. Nonlinear coordinate changes and
their Jacobians are left to consumers.

Use qualified definitions or import this function before extending it.

# Examples

```julia
import AbstractQuadratureRules
using AbstractQuadratureRules: AbstractQuadratureRule, nodes_weights

struct TwoPoint <: AbstractQuadratureRule end

function AbstractQuadratureRules.nodes_weights(::TwoPoint)
    x = inv(sqrt(3.0))
    return ([-x, x], [1.0, 1.0])
end

rule = TwoPoint()
x, w = nodes_weights(rule, 0.0, 2.0)
sum(w .* x.^2)                     # ≈ 8/3
sum(wi * xi^2 for (xi, wi) in rule) # ≈ 2/3 on [-1, 1]
```
"""
function nodes_weights end

function nodes_weights(rule, a, b)
    x, w = nodes_weights(rule)
    h = (b - a) / 2
    return (a .+ h .* (x .+ 1), h .* w)
end

"""
    nodes(rule)

Return the node vector of `rule` by calling [`nodes_weights`](@ref) once. It is a qualified
convenience accessor; use [`nodes_weights`](@ref) directly when both vectors are needed.
"""
function nodes(rule)
    x, _ = nodes_weights(rule)
    return x
end

"""
    weights(rule)

Return the weight vector of `rule` by calling [`nodes_weights`](@ref) once. It is a
qualified convenience accessor; use [`nodes_weights`](@ref) directly when both vectors are
needed.
"""
function weights(rule)
    _, w = nodes_weights(rule)
    return w
end

"""
    nnodes(rule)

Return the number of nodes of `rule` by calling [`nodes_weights`](@ref) once. It is a
qualified convenience accessor.
"""
function nnodes(rule)
    x, _ = nodes_weights(rule)
    return length(x)
end

function Base.length(rule::AbstractQuadratureRule)
    return nnodes(rule)
end

function Base.eachindex(rule::AbstractQuadratureRule)
    x, w = nodes_weights(rule)
    return eachindex(x, w)
end

function Base.getindex(rule::AbstractQuadratureRule, i)
    x, w = nodes_weights(rule)
    return (x[i], w[i])
end

function Base.firstindex(rule::AbstractQuadratureRule)
    x, w = nodes_weights(rule)
    return first(eachindex(x, w))
end

function Base.lastindex(rule::AbstractQuadratureRule)
    x, w = nodes_weights(rule)
    return last(eachindex(x, w))
end

function Base.collect(rule::AbstractQuadratureRule)
    x, w = nodes_weights(rule)
    return collect(zip(x, w))
end

function Base.iterate(rule::AbstractQuadratureRule)
    x, w = nodes_weights(rule)
    zipped = zip(x, w)
    next = iterate(zipped)
    next === nothing && return nothing
    item, state = next
    return item, (zipped, state)
end

function Base.iterate(::AbstractQuadratureRule, state)
    zipped, zstate = state
    next = iterate(zipped, zstate)
    next === nothing && return nothing
    item, nextstate = next
    return item, (zipped, nextstate)
end

Base.IteratorEltype(::Type{<:AbstractQuadratureRule}) = Base.EltypeUnknown()

"""
    as_integrals_algorithm(rule)

Return an `Integrals.QuadratureRule` algorithm that evaluates `rule` on an integral
problem. The canonical node and weight vectors are captured once, and Integrals.jl maps
them into the problem domain.

Load `Integrals` to activate this method. Only fixed quadrature rules supported by
[`nodes_weights`](@ref) can be adapted; adaptive algorithms and multidimensional cubature
are outside this interface.
"""
function as_integrals_algorithm end
