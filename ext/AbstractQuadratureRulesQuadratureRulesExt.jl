module AbstractQuadratureRulesQuadratureRulesExt

import AbstractQuadratureRules
import QuadratureRules

function AbstractQuadratureRules.measure(::QuadratureRules.QuadratureRule)
    return AbstractQuadratureRules.LebesgueMeasure()
end

function AbstractQuadratureRules.nodes_weights(rule::QuadratureRules.QuadratureRule)
    return (2 .* QuadratureRules.nodes(rule) .- 1, 2 .* QuadratureRules.weights(rule))
end

end
