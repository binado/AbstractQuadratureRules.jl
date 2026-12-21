# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-21

### Added

- Dependency-free `AbstractQuadratureRule` and `nodes_weights` interface for fixed-node rules with native domains and integration measures. Finite Lebesgue rules support affine rescaling.
- Materialized Legendre, Lobatto, Radau, Chebyshev (I–IV), Jacobi, Laguerre, and Hermite rules with optional FastGaussQuadrature constructors.
- Optional QuadratureRules.jl and Integrals.jl extensions, including `as_integrals_algorithm`.
- Documentation and tests covering clean-environment loading, provider load orders, composite rules, and downstream consumers.

### Changed

- Lowered the minimum supported Julia version from 1.13 to 1.11.
- Relaxed the `GaussLegendreRule` node and weight element bound from `Real` to `Number`, so traced or wrapper number types that are not subtypes of `Real` can be stored. `nodes_weights` now promises numeric rather than real vectors.
