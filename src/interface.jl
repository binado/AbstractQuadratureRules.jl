"""
    AbstractQuadratureRule

Abstract supertype for fixed-node quadrature rules with a native interval and integration measure.

Subtyping opts into the collection methods `length`, `eachindex`, indexing with
`rule[i]`, and iteration yielding `(node, weight)` pairs. Providers implement
[`nodes_weights`](@ref) and [`measure`](@ref), and must return the same nodes and weights on every call for a
fixed rule. The vectors are treated as read-only by consumers and may be borrowed.

Rules are not restricted to positive weights. A consumer that needs nonnegative weights,
for example to take square roots, must enforce that itself. Rules with endpoint nodes may
also be unsuitable for a particular integrand.
"""
abstract type AbstractQuadratureRule end

# Weight exponents must exceed -1 for the weight function to be integrable.
function _check_exponents(exponents...)
    all(>(-1), exponents) ||
        throw(ArgumentError("weight exponents must be greater than -1, got $exponents"))
    return nothing
end

"""
    AbstractMeasure

Abstract supertype for integration measures returned by [`measure`](@ref).
"""
abstract type AbstractMeasure end

"""
    LebesgueMeasure()

Ordinary integration with respect to `dx`.
"""
struct LebesgueMeasure <: AbstractMeasure end

"""
    JacobiMeasure(α, β)

Jacobi measure `(1 - x)^α (1 + x)^β dx` on `[-1, 1]`, with both exponents above -1.
"""
struct JacobiMeasure{A, B} <: AbstractMeasure
    α::A
    β::B
    function JacobiMeasure(α::A, β::B) where {A, B}
        _check_exponents(α, β)
        return new{A, B}(α, β)
    end
end

"""
    LaguerreMeasure(α)

Laguerre measure `x^α exp(-x) dx` on `[0, Inf)`, with `α > -1`.
"""
struct LaguerreMeasure{A} <: AbstractMeasure
    α::A
    function LaguerreMeasure(α::A) where {A}
        _check_exponents(α)
        return new{A}(α)
    end
end

"""
    HermiteMeasure()

Hermite measure `exp(-x^2) dx` on the real line.
"""
struct HermiteMeasure <: AbstractMeasure end

"""
    domain(rule)
    domain(m::AbstractMeasure)

Return the native interval as an increasing pair of endpoints, possibly infinite.
By default, use the canonical interval of [`measure(rule)`](@ref measure).
Providers must override `domain(rule)` if their native interval differs.
"""
domain(rule) = domain(measure(rule))
domain(::AbstractMeasure) = (-1, 1)
domain(::LaguerreMeasure) = (0, Inf)
domain(::HermiteMeasure) = (-Inf, Inf)

"""
    measure(rule)

Return the integration measure already incorporated in the weights of `rule`.
There is no default: every provider must define this method, so that a weighted rule cannot
be mistaken for an ordinary one. Rules for integration with respect to `dx` return
[`LebesgueMeasure`](@ref).
`JacobiMeasure(0, 0)` also represents ordinary integration with respect to `dx`.
"""
function measure end

"""
    nodes_weights(rule) -> (nodes, weights)
    nodes_weights(rule, a, b) -> (nodes, weights)

Return the nodes and weights of `rule` as a pair of nonempty, equally indexed numeric
vectors, whose elements need only be `Number` (not necessarily `Real`).
The pair approximates integration over [`domain(rule)`](@ref domain) with respect to
[`measure(rule)`](@ref measure). The default is ordinary integration on `[-1, 1]`.
The weights already include the measure, so use `sum(w .* f.(x))` directly.

The returned vectors preserve node order and numerical precision. They may be borrowed,
so consumers must treat them as read-only. A fixed rule represents the same nodes and
weights on every call; providers should cache expensive construction. Implementations
should not rescan the vectors on every evaluation.

The three-argument form maps a finite native interval `(lo, hi)` with Lebesgue measure
onto the bounds `[a, b]`. For `h = (b - a) / (hi - lo)` the result is
`(a .+ h .* (x .- lo), h .* w)`. Reversed bounds produce a signed integral and equal
bounds produce zero weights. Weighted and infinite-domain rules require an explicit
change of variables and raise `ArgumentError` here.

Use qualified definitions or import this function before extending it.

# Examples

```julia
import AbstractQuadratureRules
using AbstractQuadratureRules: AbstractQuadratureRule, LebesgueMeasure, nodes_weights

struct TwoPoint <: AbstractQuadratureRule end

AbstractQuadratureRules.measure(::TwoPoint) = LebesgueMeasure()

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

_islebesgue(::AbstractMeasure) = false
_islebesgue(::LebesgueMeasure) = true
_islebesgue(m::JacobiMeasure) = iszero(m.α) && iszero(m.β)

function _finite_domain(rule)
    _islebesgue(measure(rule)) ||
        throw(ArgumentError("affine rescaling requires Lebesgue measure"))
    lo, hi = domain(rule)
    (isfinite(lo) && isfinite(hi) && lo < hi) ||
        throw(ArgumentError("the native interval must have finite, increasing endpoints"))
    return lo, hi
end

"""
    affine_map(rule, a, b) -> (shift, scale)

Return the affine map from the native [`domain`](@ref) of `rule` onto `[a, b]`, without
allocating mapped vectors. A node `x` maps to `shift + scale * x` and its weight `w` to
`scale * w`, so the integral over `[a, b]` is `scale` times the sum of
`w * f(shift + scale * x)`. The consumer chooses how to evaluate that sum.

Like `nodes_weights(rule, a, b)`, this needs Lebesgue measure on a finite native interval
and raises `ArgumentError` otherwise. The two agree up to rounding; use `nodes_weights` when
endpoint nodes must land exactly on `a`.

# Examples

```julia
x, w = nodes_weights(rule)
shift, scale = AbstractQuadratureRules.affine_map(rule, a, b)
scale * sum(i -> w[i] * f(shift + scale * x[i]), eachindex(x, w))
```
"""
function affine_map(rule, a, b)
    lo, hi = _finite_domain(rule)
    scale = (b - a) / (hi - lo)
    shift = (a + b) / 2 - scale * ((lo + hi) / 2)
    return shift, scale
end

function nodes_weights(rule, a, b)
    return _rescale(rule, _finite_domain(rule), a, b)
end

function _rescale(rule, (lo, hi), a, b)
    x, w = nodes_weights(rule)
    h = (b - a) / (hi - lo)
    return (a .+ h .* (x .- lo), h .* w)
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
problem. Only rules with Lebesgue measure on a finite interval are supported.
The adapter maps the pair to `[-1, 1]` once if needed, then Integrals.jl maps it into
the problem domain.

Load `Integrals` to activate this method. Only fixed quadrature rules supported by
[`nodes_weights`](@ref) can be adapted; adaptive algorithms and multidimensional cubature
are outside this interface.
"""
function as_integrals_algorithm end
