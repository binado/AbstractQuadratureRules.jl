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

for (Rule, generator) in (
        (:GaussLegendreRule, :gausslegendre),
        (:GaussLobattoRule, :gausslobatto),
        (:GaussRadauRule, :gaussradau),
        (:GaussChebyshevTRule, :gausschebyshevt),
        (:GaussChebyshevURule, :gausschebyshevu),
        (:GaussChebyshevVRule, :gausschebyshevv),
        (:GaussChebyshevWRule, :gausschebyshevw),
        (:GaussHermiteRule, :gausshermite),
    )
    @eval function $Rule(n::Integer)
        n > 0 || throw(ArgumentError("number of nodes must be positive"))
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
