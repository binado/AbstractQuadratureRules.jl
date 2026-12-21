module AbstractQuadratureRulesFastGaussQuadratureExt

import AbstractQuadratureRules:
    GaussChebyshevTRule,
    GaussChebyshevURule,
    GaussChebyshevVRule,
    GaussChebyshevWRule,
    GaussHermiteRule,
    GaussJacobiRule,
    GaussLaguerreRule,
    GaussLegendreRule,
    GaussLobattoRule,
    GaussRadauRule
import FastGaussQuadrature

for (Rule, generator, min_nodes) in (
        (:GaussLegendreRule, :gausslegendre, 1),
        (:GaussLobattoRule, :gausslobatto, 2),
        (:GaussRadauRule, :gaussradau, 1),
        (:GaussChebyshevTRule, :gausschebyshevt, 1),
        (:GaussChebyshevURule, :gausschebyshevu, 1),
        (:GaussChebyshevVRule, :gausschebyshevv, 1),
        (:GaussChebyshevWRule, :gausschebyshevw, 1),
        (:GaussHermiteRule, :gausshermite, 1),
    )
    @eval function $Rule(n::Integer)
        n >= $min_nodes ||
            throw(ArgumentError("number of nodes must be at least $($min_nodes)"))
        return $Rule(FastGaussQuadrature.$generator(n)...)
    end
end

function GaussJacobiRule(n::Integer, α, β)
    n > 0 || throw(ArgumentError("number of nodes must be positive"))
    x, w = FastGaussQuadrature.gaussjacobi(n, α, β)
    return GaussJacobiRule(x, w, α, β)
end

function GaussLaguerreRule(n::Integer, α = 0)
    n > 0 || throw(ArgumentError("number of nodes must be positive"))
    x, w = FastGaussQuadrature.gausslaguerre(n, α)
    return GaussLaguerreRule(x, w, α)
end

end
