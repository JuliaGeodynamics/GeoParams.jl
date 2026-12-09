# Elastic and plastic laws become native RheologyCalculator elements: RheologyCalculator
# finds elastic history and plastic multipliers by dispatching on its own element types.

function to_rcmodel(e::ConstantElasticity, args::NamedTuple = (;))
    G, Kb = e.G.val, e.Kb.val
    return isinf(Kb) ? RM.IncompressibleElasticity(G) : RM.Elasticity(promote(G, Kb)...)
end

# Softening laws are evaluated at the accumulated plastic strain `EII` of the point.
_softened(p, args) = _softened(p, args, get(args, :EII, zero(p.ϕ.val)))
_softened(p, args, EII) = (; C = p.softening_C(EII, p.C.val), ϕ = p.softening_ϕ(EII, p.ϕ.val))

# `DruckerPrager` has no viscoplastic regularization: η_vp = 0.
function to_rcmodel(p::DruckerPrager, args::NamedTuple = (;))
    (; C, ϕ) = _softened(p, args)
    return RM.DruckerPrager(C, ϕ, p.Ψ.val, zero(C))
end

function to_rcmodel(p::DruckerPrager_regularised, args::NamedTuple = (;))
    (; C, ϕ) = _softened(p, args)
    return RM.DruckerPrager(C, ϕ, p.Ψ.val, p.η_vp.val)
end

function to_rcmodel(p::DruckerPragerCap, args::NamedTuple = (;))
    EII = get(args, :EII, zero(p.ϕ.val))
    (; C, ϕ) = _softened(p, args, EII)
    return RM.DruckerPragerCap(; C, ϕ, ψ = p.softening_Ψ(EII, p.Ψ.val), η_vp = p.η_vp.val, Pt = p.pT.val)
end
