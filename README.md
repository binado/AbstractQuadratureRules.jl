# AbstractQuadratureRules.jl

[![CI](https://github.com/binado/AbstractQuadratureRules.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/AbstractQuadratureRules.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A dependency-free Julia interface for fixed-node, one-dimensional quadrature rules.

A package that precomputes a table at integration nodes needs access to the nodes and weights before it can evaluate an integral. AbstractQuadratureRules gives consumers one way to obtain that data and gives rule authors two methods to implement.

## Install

AbstractQuadratureRules requires Julia 1.11 or later.

```julia
import Pkg
Pkg.add(url="https://github.com/binado/AbstractQuadratureRules.jl")
```

Optional provider integrations activate when their packages are loaded:

- FastGaussQuadrature.jl adds integer-order constructors for Legendre, Lobatto, Radau, Chebyshev (I–IV), Jacobi, Laguerre, and Hermite rules.
- QuadratureRules.jl rules participate through `nodes_weights`.
- Integrals.jl adds `AbstractQuadratureRules.as_integrals_algorithm(rule)` and support for its own rules.

## Usage

Define a rule by implementing `nodes_weights` and `measure`:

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
sum(w .* x.^2) # ≈ 8/3
```

The shared materialized rule can be constructed from node and weight vectors without a provider. The integer-order constructor below requires FastGaussQuadrature.jl:

```julia
using AbstractQuadratureRules, FastGaussQuadrature

rule = GaussLegendreRule(32)
x, w = nodes_weights(rule)
u, v = nodes_weights(rule, 0.0, 1.0)
```

With Integrals.jl loaded, adapt a rule explicitly:

```julia
using AbstractQuadratureRules, Integrals

prob = IntegralProblem((x, p) -> x^2, (0.0, 2.0))
sol = solve(prob, AbstractQuadratureRules.as_integrals_algorithm(rule))
```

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

`AbstractQuadratureRules.affine_map(rule, a, b)` returns the `(shift, scale)` of the same map without allocating mapped vectors.

Affine rescaling and the Integrals.jl adapter require a finite native interval and Lebesgue measure. Both `LebesgueMeasure()` and `JacobiMeasure(0, 0)` qualify. For other weighted or unbounded rules, use the native pair directly.

See the [documentation](https://binado.github.io/AbstractQuadratureRules.jl/dev/) for the full contract, collection behavior, and downstream examples.

## License

MIT. See [LICENSE](LICENSE).
