```@meta
CurrentModule = AbstractQuadratureRules
```

# AbstractQuadratureRules.jl

AbstractQuadratureRules.jl is a dependency-free Julia interface for fixed-node, one-dimensional quadrature rules.

A package that precomputes a table at integration nodes needs access to the nodes and weights before it can evaluate an integral. This package gives consumers one way to obtain that data and gives rule authors two methods to implement.

## What users write

A rule author implements two methods: `nodes_weights` for the data and `measure` for what the weights include. This two-point example integrates polynomials through degree three on the reference interval.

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

With Integrals.jl loaded, the same rule can be used in a SciML problem. The explicit adapter also works with foreign rule types.

```julia
using Integrals
using AbstractQuadratureRules

prob = IntegralProblem((x, p) -> x^2, (0.0, 2.0))
sol = solve(prob, AbstractQuadratureRules.as_integrals_algorithm(rule))
sol.u # ≈ 8/3
```

## Core contract

The core has no required package dependencies. Numerical providers and solvers are optional Julia package extensions. The package does not ship a quadrature generator, adaptive solver, or domain-specific integration code.

- Subtyping `AbstractQuadratureRule` opts into collection behavior. Consumers dispatch through `nodes_weights(rule)` so existing types can participate without changing their inheritance.
- Return a pair of nonempty, equally indexed numeric vectors (elements need only be `Number`, not necessarily `Real`) for the native domain and measure. A constant-exact rule has weights summing to the total mass of the measure, which is two for the default rule convention.
- Preserve node order and numerical precision. The vectors may be borrowed. Consumers treat them as read-only. A fixed rule represents the same nodes and weights on every call. Providers should cache expensive construction.
- For a finite native interval `(lo, hi)` with Lebesgue measure, `nodes_weights(rule, a, b)` maps to the bounds using `h = (b - a) / (hi - lo)` and returns `(a .+ h .* (x .- lo), h .* w)`. Reversed bounds give a signed integral and equal bounds give zero weights. Consumers handle nonlinear changes of variables. To avoid allocating the mapped vectors, `AbstractQuadratureRules.affine_map(rule, a, b)` returns `(shift, scale)`: nodes map to `shift + scale * x` and weights to `scale * w`.
- The core permits signed weights. A consumer using square roots of weights must enforce nonnegativity itself. A rule with endpoint nodes can also be unsuitable for a particular integrand.

Use qualified definitions or explicitly import a function before extending it. Implementations own the contract. Avoid rescanning the vectors on every evaluation.

## Domains and measures

`nodes_weights(rule)` returns the native pair. Every provider must define `measure(rule)`; there is no default, so a weighted rule cannot be mistaken for an ordinary one. Ordinary integration with respect to `dx` is `LebesgueMeasure()`. The default `domain(rule)` calls `domain(measure(rule))`, which is `(-1, 1)` for that measure. Providers must override `domain(rule)` when the native interval differs from the measure’s default. For example, a rule reporting `LaguerreMeasure(α)` inherits `(0, Inf)`.

```julia
using AbstractQuadratureRules

struct UnitMidpoint end
AbstractQuadratureRules.measure(::UnitMidpoint) = LebesgueMeasure()
AbstractQuadratureRules.domain(::UnitMidpoint) = (0, 1)
AbstractQuadratureRules.nodes_weights(::UnitMidpoint) = ([0.5], [1.0])

nodes_weights(UnitMidpoint(), 2, 6) # ([4.0], [4.0])
```

The weights already include the integration measure. For example, the following sum approximates the integral of `x² exp(-x²)` over the real line.

```julia
using AbstractQuadratureRules, FastGaussQuadrature
using AbstractQuadratureRules: domain, measure

hermite = GaussHermiteRule(8)
domain(hermite)  # (-Inf, Inf)
measure(hermite) # HermiteMeasure()
sum(w * x^2 for (x, w) in hermite) # ≈ sqrt(π) / 2
```

Affine rescaling and the Integrals.jl adapter require a finite native interval and Lebesgue measure. Both `LebesgueMeasure()` and `JacobiMeasure(0, 0)` qualify. For other weighted or unbounded rules, use the native pair directly.

## Materialized rules

All ten rule types accept stored node and weight vectors without a provider. Replace the node count `n` below with `nodes, weights` and retain any measure parameters. For example, `GaussJacobiRule(nodes, weights, α, β)` stores both exponents.

| Constructor with FastGaussQuadrature loaded | Native interval | Measure |
| --- | --- | --- |
| `GaussLegendreRule(n)` | `[-1, 1]` | `LebesgueMeasure()` |
| `GaussLobattoRule(n)` (both endpoints, n ≥ 2) | `[-1, 1]` | `LebesgueMeasure()` |
| `GaussRadauRule(n)` (left endpoint) | `[-1, 1]` | `LebesgueMeasure()` |
| `GaussChebyshevTRule(n)` | `[-1, 1]` | `JacobiMeasure(-1//2, -1//2)` |
| `GaussChebyshevURule(n)` | `[-1, 1]` | `JacobiMeasure(1//2, 1//2)` |
| `GaussChebyshevVRule(n)` | `[-1, 1]` | `JacobiMeasure(-1//2, 1//2)` |
| `GaussChebyshevWRule(n)` | `[-1, 1]` | `JacobiMeasure(1//2, -1//2)` |
| `GaussJacobiRule(n, α, β)` | `[-1, 1]` | `JacobiMeasure(α, β)` |
| `GaussLaguerreRule(n, α)` (default α = 0) | `[0, Inf)` | `LaguerreMeasure(α)` |
| `GaussHermiteRule(n)` | `(-Inf, Inf)` | `HermiteMeasure()` |

### Shared Gauss–Legendre rule

[`GaussLegendreRule`](@ref) is defined and exported in the core so consumers can import and re-export the same type. The two-vector constructor works with no numerical provider loaded.

```julia
using AbstractQuadratureRules, FastGaussQuadrature

rule = GaussLegendreRule(32)
x, w = nodes_weights(rule)
u, v = nodes_weights(rule, 0.0, 1.0)
```

The integer-order constructor requires FastGaussQuadrature.jl to be loaded so that the `AbstractQuadratureRulesFastGaussQuadratureExt` extension is active. Here `n` counts nodes. The canonical pair is generated once and reused.

```julia
using AbstractQuadratureRules

rule = GaussLegendreRule([-1.0, 1.0], [1.0, 1.0]) # no provider needed
```

## Derived behavior

| API | Behavior |
| --- | --- |
| `nodes(rule)`, `weights(rule)`, `nnodes(rule)` | Public, qualified convenience accessors derived from the pair. Use one `nodes_weights` call when both are needed. |
| `length(rule)` | Number of node-weight pairs. |
| `eachindex(rule)` | Common indices of both vectors. Support `rule[i]` returning `(x[i], w[i])` on those indices. |
| Iteration | Yield `(node, weight)` in provider order. Obtain the vectors once and carry the zipped iterator and its state through subsequent calls. |
| `eltype` | The yielded tuple type, which may have differing node and weight types. Default to `Base.EltypeUnknown()` for iteration when it cannot be inferred from the rule type. Providers can specialize the trait and type-level `eltype` together. |

Only Base fallbacks for subtypes of `AbstractQuadratureRule` are defined. Foreign objects retain their native iteration and indexing semantics. Keep equality, hashing, approximate equality, and algebraic order with each provider. Equal nodes alone do not determine metadata or object identity, and node count need not equal polynomial exactness.

## Optional interoperability

### QuadratureRules.jl

Load QuadratureRules.jl to add a `nodes_weights` method for `QuadratureRules.QuadratureRule`. Its concrete rules use the unit interval, so the extension converts `(u, v)` to `(2 .* u .- 1, 2 .* v)`. Existing accessors, constructors, comparison, and callable behavior stay intact.

```julia
using AbstractQuadratureRules, QuadratureRules

rule = RadauLegendreQuadrature(8, :left)
x, w = nodes_weights(rule)
x, w = nodes_weights(rule, 0.0, 1.0)
```

### Integrals.jl into the interface

Load Integrals.jl to extract nodes and weights from its algorithms:

- `Integrals.GaussLegendre` returns its stored reference data for one subinterval. For a composite rule, the extension maps the base rule onto each equal subinterval partitioning `[-1, 1]` and concatenates the resulting pairs; `subintervals` is never silently dropped.
- A one-dimensional `Integrals.QuadratureRule` evaluates its generator at the requested count once per extraction. Only scalar nodes on the standard interval fit v0.1. Adaptive algorithms and multidimensional cubature are not supported.

### The interface into SciML

Load Integrals.jl to activate [`as_integrals_algorithm`](@ref). It first maps any other finite Lebesgue interval to `[-1, 1]`. It captures the canonical pair once and lets `Integrals.QuadratureRule` map it into the problem domain, build the solution, and handle solver options.

```julia
using AbstractQuadratureRules, Integrals

rule = GaussLegendreRule([-1.0, 1.0], [1.0, 1.0])
prob = IntegralProblem((x, p) -> x^2, (0.0, 2.0))
sol = solve(prob, AbstractQuadratureRules.as_integrals_algorithm(rule))
```

Direct `solve(prob, rule)` syntax is intentionally not provided in v0.1; use the explicit adapter.

## Downstream examples

BackgroundCosmology.jl and GWBackground.jl can consume the same third-party rule without depending on each other. Both depend only on this package's interface and load the optional provider extension for the rule they accept.

### BackgroundCosmology.jl

BackgroundCosmology.jl can use a provider rule for scalar scale-factor integration while preserving its adaptive SciML path:

```julia
using AbstractQuadratureRules, QuadratureRules

rule = QuadratureRules.GaussLegendreQuadrature(32)
nodes, weights = nodes_weights(rule, 0.0, 1.0)
integral = sum(weights .* integrand.(nodes))
```

The canonical pair can also be used directly in hot loops to avoid allocating mapped vectors.

### GWBackground.jl

GWBackground.jl can re-export the shared [`GaussLegendreRule`](@ref) for sky integration and use the same interface for scale-factor integration and declination quadrature:

```julia
using AbstractQuadratureRules, QuadratureRules

rule = QuadratureRules.RadauLegendreQuadrature(64, :left)
cosθ, wθ = nodes_weights(rule, -1.0, 1.0)
# Build the azimuthal grid and evaluate the detector kernel owned by GWBackground.jl.
```

The redshift Jacobian, azimuthal grid, and batched detector kernel stay in GWBackground.jl. A specialized spherical Bessel method can bypass fixed quadrature entirely.
