# API reference

```@meta
CurrentModule = AbstractQuadratureRules
```

## Module

```@docs
AbstractQuadratureRules
```

## Rule interface

```@docs
AbstractQuadratureRule
nodes_weights
domain
measure
affine_map
AbstractMeasure
LebesgueMeasure
JacobiMeasure
LaguerreMeasure
HermiteMeasure
nodes
weights
nnodes
as_integrals_algorithm
```

## Materialized rules

```@docs
GaussLegendreRule
GaussLobattoRule
GaussRadauRule
GaussChebyshevTRule
GaussChebyshevURule
GaussChebyshevVRule
GaussChebyshevWRule
GaussJacobiRule
GaussLaguerreRule
GaussHermiteRule
```
