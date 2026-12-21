module AbstractQuadratureRulesFastGaussQuadratureExt

import AbstractQuadratureRules: GaussLegendreRule
using FastGaussQuadrature: gausslegendre

function GaussLegendreRule(n::Integer)
    n > 0 || throw(ArgumentError("number of nodes must be positive"))
    return GaussLegendreRule(gausslegendre(n)...)
end

end
