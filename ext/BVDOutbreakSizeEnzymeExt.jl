module BVDOutbreakSizeEnzymeExt

import BVDOutbreakSize
using ADTypes: AutoEnzyme
using Enzyme: Enzyme, EnzymeRules

# Reverse-mode Enzyme with runtime activity (so per-value activity is
# resolved through the distribution constructors) and a `Duplicated`
# function annotation (so the closure over the observed data is
# differentiated, not treated as read-only). An opt-in alternative to the
# default Mooncake backend.
#
# The `SpecialFunctions.gamma` EnzymeRule that the Beta and
# NegativeBinomial normalising constants need is supplied by
# `CensoredDistributions`'s own Enzyme extension (a package dependency),
# so it is not redefined here. Doing so would overwrite that method and
# break precompilation.
function BVDOutbreakSize.enzyme_adtype()
    return AutoEnzyme(;
        mode = Enzyme.set_runtime_activity(Enzyme.Reverse),
        function_annotation = Enzyme.Duplicated
    )
end

# The functions `src/mooncake_rules.jl` marks as passing no derivative, on
# the same data types. Without this Enzyme's type analysis of
# `censoring_cap` does not finish.
EnzymeRules.inactive(
    ::typeof(BVDOutbreakSize.censoring_cap), ::Vector{<:Integer},
    ::Union{Missing, Vector{<:Integer}}, ::BVDOutbreakSize._CapHistory
) = nothing
EnzymeRules.inactive(
    ::typeof(BVDOutbreakSize.sum_to_zero_basis), ::Integer
) = nothing
EnzymeRules.inactive(
    ::typeof(BVDOutbreakSize._embedded_sum_to_zero_basis), ::Integer,
    ::AbstractVector{<:Integer}
) = nothing
# Held out of the gradient by design: it reaches reported quantities only.
EnzymeRules.inactive(::typeof(BVDOutbreakSize._detached), args...) = nothing

end
