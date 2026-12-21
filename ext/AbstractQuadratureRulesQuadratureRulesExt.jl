module AbstractQuadratureRulesQuadratureRulesExt

import AbstractQuadratureRules
import QuadratureRules

function AbstractQuadratureRules.nodes_weights(rule::QuadratureRules.QuadratureRule)
    return (2 .* QuadratureRules.nodes(rule) .- 1, 2 .* QuadratureRules.weights(rule))
end

end
