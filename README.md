# AbstractQuadratureRules.jl

[![CI](https://github.com/binado/AbstractQuadratureRules.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/AbstractQuadratureRules.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A dependency-free Julia interface for fixed-node, one-dimensional quadrature rules.

A package that precomputes a table at integration nodes needs access to the nodes and weights before it can evaluate an integral. AbstractQuadratureRules gives consumers one way to obtain that data and gives rule authors one method to implement.

## Install

AbstractQuadratureRules requires Julia 1.11 or later.

```julia
import Pkg
Pkg.add(url="https://github.com/binado/AbstractQuadratureRules.jl")
```

Optional provider integrations activate when their packages are loaded:

- FastGaussQuadrature.jl adds the integer-order `GaussLegendreRule(n)` constructor.
- QuadratureRules.jl rules participate through `nodes_weights`.
- Integrals.jl adds `AbstractQuadratureRules.as_integrals_algorithm(rule)` and support for its own rules.

## Usage

Define a rule by implementing `nodes_weights`:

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

See the [documentation](https://binado.github.io/AbstractQuadratureRules.jl/dev/) for the full contract, collection behavior, and downstream examples.

## License

MIT. See [LICENSE](LICENSE).
