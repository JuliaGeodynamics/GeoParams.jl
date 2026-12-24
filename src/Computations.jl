using GeoParams: AbstractMaterialParam, AbstractMaterialParamsStruct, phase_not_found
using ..Units
using Parameters, Unitful
using StaticArrays

# Computational routines needed for computations with the MaterialParams structure

# with tuple & vector - apply for all phases in MatParam
# function compute_param!(
#     fn::F, rho::AbstractVector, MatParam::NTuple{N,AbstractMaterialParamsStruct}, args
# ) where {F<:Function,N}
#     return rho .= map(x -> fn(x, P, T), MatParam)
# end

# each individual calculation
# function compute_param(
#     fn::F, MatParam::NTuple{N,AbstractMaterialParamsStruct}, args
# ) where {F<:Function,N}
#     return map(x -> fn(x, args), MatParam)
# end

#---------------------------------------------------------------------------------------------------------------------------#
# Computational routines for Phases

# performs computation given a single Phase
@generated function compute_param(
        fn::F, MatParam::NTuple{N, AbstractMaterialParamsStruct}, Phase::Int64, args::Vararg{Any, NA}
    ) where {F <: Function, N, NA}
    return quote
        @inline
        Base.Cartesian.@nexprs $N i -> (MatParam[i].Phase == Phase) && return fn(MatParam[i], args...)
        phase_not_found()
    end
end

@generated function compute_param(
        fn::F, MatParam::NTuple{N, AbstractMaterialParamsStruct}, phase_ratios::Union{SVector{N}, NTuple{N}}, args::Vararg{Any, NA}
    ) where {F <: Function, N, NA}
    return quote
        Base.@_inline_meta
        # Starting from the first phase gives the sum its unit.
        x = fn(MatParam[1], args...) * phase_ratios[1]
        Base.Cartesian.@nexprs $(N - 1) i -> x += fn(MatParam[i + 1], args...) * phase_ratios[i + 1]
        return x
    end
end

@inline function compute_param(
        fn::F, MatParam::AbstractVector{AbstractMaterialParamsStruct}, Phase::Union{SArray, Int64}, args::Vararg{Any, NA}
    ) where {F <: Function, NA}
    return compute_param(fn, Tuple(MatParam), Phase, args...)
end

# At least one argument beyond `MatParam` is required, here and in the variadic
# `compute_*` fallbacks that forward here: together those two would make `fn(MatParam)`
# dispatch to itself. Parameters whose value takes no arguments supply their own
# single-argument `compute_*` method, which is more specific than the fallback.
@inline function compute_param(fn::F, MatParam::Union{AbstractMaterialParamsStruct, AbstractMaterialParam}, arg, args::Vararg{Any, NA}) where {F <: Function, NA}
    return fn(MatParam, arg, args...)
end

# @inline function compute_param(fn::F, MatParam::AbstractMaterialParamsStruct, args::Vararg{Any, NA}) where {F <: Function, NA}
#     return fn(MatParam, args...)
# end

@inline function compute_param!(
        fn::F, rho::AbstractArray, MatParam::AbstractMaterialParam, args
    ) where {F}
    return @inbounds for I in eachindex(rho)
        k = keys(args)
        v = getindex.(values(args), I)      # works for scalars & arrays thanks to overload (above)
        argsi = (; zip(k, v)...)
        rho[I] = compute_param(fn, MatParam, argsi)
    end
end

@inline function compute_param!(
        fn::F,
        rho::AbstractArray,
        MatParam::NTuple{N, AbstractMaterialParamsStruct},
        Phases::AbstractArray{Int64},
        args,
    ) where {F <: Function, N}
    # A homogeneous tuple supports type-stable dynamic indexing. Check the
    # phase numbering once per array call, preserving the general lookup for
    # sparse, reordered, or duplicate IDs and heterogeneous material types.
    if N >= 8 && isconcretetype(eltype(MatParam)) && all(i -> MatParam[i].Phase == i, 1:N)
        return @inbounds for I in eachindex(Phases)
            phase = Phases[I]
            1 <= phase <= N || phase_not_found()
            k = keys(args)
            v = getindex.(values(args), I)
            argsi = (; zip(k, v)...)
            rho[I] = fn(MatParam[phase], argsi)
        end
    end
    return @inbounds for I in eachindex(Phases)
        k = keys(args)
        v = getindex.(values(args), I)      # works for scalars & arrays thanks to overload (above)
        argsi = (; zip(k, v)...)
        rho[I] = compute_param(fn, MatParam, Phases[I], argsi)
    end
end

function compute_param!(
        fn::F,
        rho::AbstractArray,
        MatParam::Vector{AbstractMaterialParamsStruct},
        Phases::AbstractArray,
        args,
    ) where {F <: Function}
    return compute_param!(fn, rho, Tuple(MatParam), Phases, args)
end

#Phase PhaseRatios

function compute_param!(
        fn::F,
        rho::AbstractArray{_T, N},
        MatParam::NTuple{K, AbstractMaterialParamsStruct},
        PhaseRatio::AbstractArray{_T, M},
        args,
    ) where {F <: Function, _T, N, M, K}
    if M != (N + 1)
        error("The PhaseRatios array should have one dimension more than the other arrays")
    end
    #I1 = last(rho)
    return @inbounds for I in CartesianIndices(rho)
        k = keys(args)
        v = getindex.(values(args), Tuple(I)...)   # works for scalars & arrays thanks to overload (above)
        argsi = (; zip(k, v)...)
        # unroll the dot product
        val = Ref(zero(_T))
        ntuple(Val(K)) do i
            Base.@_inline_meta
            val[] += PhaseRatio[I.I..., i] * fn(MatParam[i], argsi)
        end
        rho[I] = val[]
    end
end

#Multiplies parameter with the fraction of a phase
@generated function compute_param_times_frac(
        fn::F, PhaseRatios::Union{NTuple{N}, SVector{N}}, MatParam::NTuple{N, AbstractMaterialParamsStruct}, argsi
    ) where {F <: Function, N}
    # Unrolled dot product
    return quote
        # Starting from the first phase gives the sum its unit.
        val = PhaseRatios[1] * fn(MatParam[1], argsi)
        Base.Cartesian.@nexprs $(N - 1) i -> val += PhaseRatios[i + 1] * fn(MatParam[i + 1], argsi)
        return val
    end
end
