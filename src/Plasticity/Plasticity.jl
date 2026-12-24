# If you want to add a new method here, feel free to do so.
# Remember to also export the function name in GeoParams.jl (in addition to here)
"""
    AbstractPlasticity{T} <: AbstractConstitutiveLaw{T}

Supertype of plastic constitutive laws such as [`DruckerPrager`](@ref), which define a yield
function and a plastic flow potential.
"""
abstract type AbstractPlasticity{T} <: AbstractConstitutiveLaw{T} end
abstract type AbstractPlasticPotential{T} <: AbstractConstitutiveLaw{T} end

export AbstractPlasticity,
    isvolumetric,
    compute_yieldfunction, # calculation routines
    compute_yieldfunction!,
    compute_plasticpotentialDerivative,
    ∂Q∂τ, ∂Q∂τII, ∂Q∂P,
    ∂F∂τII, ∂F∂P, ∂F∂λ,
    compute_εII

# The checks below are called on the new law by the inner constructors, so that every way of building or
# copying a law passes through them. The dilation angle may be negative, for compaction.
function check_angles(p::AbstractPlasticity)
    ϕ, Ψ = NumValue(p.ϕ), NumValue(p.Ψ)
    0 ≤ ϕ < 90 ||
        throw(ArgumentError("$(nameof(typeof(p))) requires a friction angle 0 ≤ ϕ < 90 in degrees; got ϕ = $ϕ"))
    isfinite(Ψ) ||
        throw(ArgumentError("$(nameof(typeof(p))) requires a finite dilation angle Ψ; got Ψ = $Ψ"))
    check_precomputed(p, :sinϕ, sind(ϕ), ϕ)
    check_precomputed(p, :cosϕ, cosd(ϕ), ϕ)
    check_precomputed(p, :sinΨ, sind(Ψ), Ψ)
    check_precomputed(p, :cosΨ, cosd(Ψ), Ψ)
    ϕmin, ϕmax = softened_range(p.softening_ϕ, ϕ)
    0 ≤ ϕmin && ϕmax < 90 ||
        throw(ArgumentError("$(nameof(typeof(p))) requires 0 ≤ ϕ < 90 at every friction angle that softening_ϕ gives; got ϕ between $ϕmin and $ϕmax"))
    return nothing
end

# The field `name` holds the sine or cosine `expected` of `angle` in degrees. The tolerance admits a law
# whose fields were rounded separately to Float32.
function check_precomputed(p, name, expected, angle)
    tol = 16 * eps(Float32) * max(1, deg2rad(abs(angle)))
    abs(NumValue(getfield(p, name)) - expected) ≤ tol ||
        throw_parameter(p, name, "$name = $expected for the angle $angle, from which it is computed if not given")
    return nothing
end

# A NaN cohesion compares as never yielding. An infinite one is a law that does not yield. The stored value may be
# negative, but the softening laws of GeoParams must not give a cohesion below zero.
function check_cohesion(p)
    C = NumValue(p.C)
    isnan(C) && throw_parameter(p, :C, "a cohesion C that is a number")
    isinf(C) && return nothing
    p.softening_C isa Union{LinearSoftening, NonLinearSoftening, DecaySoftening} || return nothing
    Cmin, Cmax = softened_range(p.softening_C, C)
    Cmin ≥ zero(C) ||
        throw(ArgumentError("$(nameof(typeof(p))) requires a cohesion C ≥ 0 at every accumulated strain; softening_C gives C between $Cmin and $Cmax"))
    return nothing
end

# Smallest and largest value that `softening` gives to a parameter of value `x` at any accumulated
# strain. These laws are monotonic in the strain, so both lie at its ends. At zero strain the stored
# value `x` is used as well.
function softened_range(softening::Union{LinearSoftening, NonLinearSoftening, DecaySoftening}, x)
    x₀, x∞ = softening(zero(x), x), softening(oftype(x, Inf), x)
    return min(x, x₀, x∞), max(x, x₀, x∞)
end
softened_range(::AbstractSoftening, x) = (x, x)

# `x / τII`, or zero at zero stress. Only the value of a dual number is tested, since the partials of
# the invariant are NaN there.
@inline function divide_by_invariant(x, τII)
    r = x / τII
    return ifelse(iszero(_plain(τII)), zero(r), r)
end

# Sine of the friction angle in effect at the accumulated strain `EII`, in the precision `Tc`, as in the
# yield functions: of the stored angle at zero strain.
@inline function _softened_sinϕ(p, ::Type{Tc}, EII) where {Tc}
    @unpack_val Tc ϕ, sinϕ = p
    EII = convert_precision(Tc, EII)
    return p.softening_ϕ isa NoSoftening || iszero(EII) ? sinϕ : sind(p.softening_ϕ(EII, ϕ))
end

include("DruckerPrager.jl")    # DP plasticity
include("DruckerPrager_regularised.jl")    # regularized DP plasticity
include("DruckerPragerCap.jl")    # DP plasticity with tensile cap

"""
    ∂Q∂τ(p::AbstractPlasticity, τij; kwargs...)

Returns the gradient of the plastic flow potential `Q` with respect to the deviatoric stress tensor
`τij` (given as a 3- or 6-component `NTuple`/`SVector`), i.e. the direction of plastic flow
``\\partial Q/\\partial \\tau_{ij}``. Also accessible as [`compute_plasticpotentialDerivative`](@ref).

For [`DruckerPrager`](@ref) and [`DruckerPrager_regularised`](@ref), an optional keyword `τII` reuses a
previously computed second invariant of `τij`. At zero stress, the apex of the cone, `Q` has no gradient and zeros
are returned by convention. [`DruckerPragerCap`](@ref) follows the same convention on its shear branch; on the
tensile cap `Q` is smooth at zero stress and zero is its gradient.

Keyword arguments (e.g. `P`, `Pf`, `EII`, `perturbation_C`) are forwarded to the component functions
and define the state at which the gradient is evaluated.
"""
function ∂Q∂τ end

"""
    ∂Q∂τII(p::AbstractPlasticity, τII; kwargs...)

Returns half the derivative of the plastic flow potential `Q` with respect to the second invariant of
the deviatoric stress, ``A_\\tau = \\tfrac{1}{2}\\partial Q/\\partial \\tau_{II}``, so that `λ̇ * ∂Q∂τII` is the
invariant of the plastic strain rate. It is `1/2` for [`DruckerPrager`](@ref) and
[`DruckerPrager_regularised`](@ref).

The diagonal components of [`∂Q∂τ`](@ref) are `Aτ * τij / τII` and the shear components are
`2Aτ * τij / τII` (engineering-shear convention); all are zero at zero stress.

`Q` of [`DruckerPragerCap`](@ref) has no derivative at the center of its cap, ``\\tau_{II} = 0`` and
``P - P_f = p_q``. The value of the shear branch, `1/2`, is returned there.
"""
function ∂Q∂τII end

"""
    ∂Q∂P(p::AbstractPlasticity, args; kwargs...)

Returns the derivative of the plastic flow potential `Q` with respect to pressure,
``\\partial Q/\\partial P``, which controls the dilatancy of the plastic flow.

`Q` of [`DruckerPragerCap`](@ref) has no derivative at the center of its cap, ``\\tau_{II} = 0`` and
``P - P_f = p_q``. The slope of the shear branch, ``-\\sin(Ψ)``, is returned there.
"""
function ∂Q∂P end

"""
    ∂F∂τII(p::AbstractPlasticity, args; kwargs...)

Returns the derivative of the yield function `F` with respect to the second invariant of the
deviatoric stress, ``\\partial F/\\partial \\tau_{II}``.

`F` of [`DruckerPragerCap`](@ref) has no derivative at the center of its cap, ``\\tau_{II} = 0`` and
``P - P_f = p_y``. The slope of the shear branch, `1`, is returned there.
"""
function ∂F∂τII end

"""
    ∂F∂P(p::AbstractPlasticity, args; kwargs...)

Returns the derivative of the yield function `F` with respect to pressure, ``\\partial F/\\partial P``, at the
state given by the keyword arguments. The accumulated strain `EII` softens the friction angle as in `F`.

`F` of [`DruckerPragerCap`](@ref) has no derivative at the center of its cap, ``\\tau_{II} = 0`` and
``P - P_f = p_y``. The slope of the shear branch, ``-\\sin(ϕ)``, is returned there.
"""
function ∂F∂P end

"""
    ∂F∂λ(p::AbstractPlasticity, args; kwargs...)

Returns the derivative of the yield function `F` with respect to the plastic multiplier `λ`, used in
the return-mapping iteration.
"""
function ∂F∂λ end

"""
    compute_plasticpotentialDerivative(p, args)

Returns the gradient of the plastic flow potential with respect to the deviatoric stress tensor for
the plasticity law or `MaterialParams` `p`; equivalent to [`∂Q∂τ`](@ref).
"""
function compute_plasticpotentialDerivative end

# Thin convenience wrappers
# 3D
@inline function ∂Q∂τ(p::AbstractPlasticity, τij::SVector{6}; kwargs...)
    return @SVector [∂Q∂τxx(p, τij; kwargs...), ∂Q∂τyy(p, τij; kwargs...), ∂Q∂τzz(p, τij; kwargs...), ∂Q∂τyz(p, τij; kwargs...), ∂Q∂τxz(p, τij; kwargs...), ∂Q∂τxy(p, τij; kwargs...)]
end

@inline function ∂Q∂τ(p::AbstractPlasticity, τij::NTuple{6}; kwargs...)
    return ∂Q∂τxx(p, τij; kwargs...), ∂Q∂τyy(p, τij; kwargs...), ∂Q∂τzz(p, τij; kwargs...), ∂Q∂τyz(p, τij; kwargs...), ∂Q∂τxz(p, τij; kwargs...), ∂Q∂τxy(p, τij; kwargs...)
end

# 2D
@inline function ∂Q∂τ(p::AbstractPlasticity, τij::SVector{3}; kwargs...)
    return @SVector [∂Q∂τxx(p, τij; kwargs...), ∂Q∂τyy(p, τij; kwargs...), ∂Q∂τxy(p, τij; kwargs...)]
end

@inline function ∂Q∂τ(p::AbstractPlasticity, τij::NTuple{3}; kwargs...)
    return ∂Q∂τxx(p, τij; kwargs...), ∂Q∂τyy(p, τij; kwargs...), ∂Q∂τxy(p, τij; kwargs...)
end

# Drucker-Prager flow directions share one invariant and reciprocal across components.
# A supplied τII is the invariant of τij, e.g. one already computed by a stress kernel.
for t in (:NTuple, :SVector)
    @eval begin
        @inline function ∂Q∂τ(
                p::Union{DruckerPrager, DruckerPrager_regularised}, τij::$(t){6};
                τII = second_invariant(τij), kwargs...
            )
            invτII = divide_by_invariant(one(τII), τII)
            half_invτII = invτII / 2
            result = (
                τij[1] * half_invτII, τij[2] * half_invτII, τij[3] * half_invτII,
                τij[4] * invτII, τij[5] * invτII, τij[6] * invτII,
            )
            return $(t === :NTuple ? :Tuple : :SVector)(result)
        end

        @inline function ∂Q∂τ(
                p::Union{DruckerPrager, DruckerPrager_regularised}, τij::$(t){3};
                τII = second_invariant(τij), kwargs...
            )
            invτII = divide_by_invariant(one(τII), τII)
            half_invτII = invτII / 2
            result = (τij[1] * half_invτII, τij[2] * half_invτII, τij[3] * invτII)
            return $(t === :NTuple ? :Tuple : :SVector)(result)
        end
    end
end

# Compute partial derivatives of a generic user-defined Q using AD
@inline ∂Q∂τ(Q::F, args::SVector; kwargs...) where {F <: Function} = ForwardDiff.gradient(Q, args)
@inline ∂Q∂τ(Q::F, args::Vector; kwargs...) where {F <: Function} = ForwardDiff.gradient(Q, args)
@inline function ∂Q∂τ(Q::F, args::NTuple{N}; kwargs...) where {N, F <: Function}
    tmp = ∂Q∂τ(Q, SVector{N}(args...))
    return ntuple(i -> tmp[i], Val(N))
end

# Wrapper for arbitrary args in the form of a NamedTuple
@inline function ∂Q∂τ(p::AbstractPlasticity, args::NamedTuple; kwargs...)
    return ∂Q∂τ(p, args.τij; kwargs...)
end
#-------------------------------------------------------------------------


#-------------------------------------------------------------------------

# Plastic finite strain and strain rate

"""
    plastic_strain(εvp::T, p::AbstractPlasticity, τij, λ̇::T, dt::T)

    Integrate the finite plastic strain. Equations from Duretz et al. 2019 G3
"""
function plastic_strain(εvp::T, p::AbstractPlasticity, τij, λ̇::T, dt::T; kwargs...) where {T}
    return εvp += plastic_strain(p, τij, λ̇; kwargs...) * dt
end

@inline function plastic_strain(p::AbstractPlasticity, τij, λ̇::Number; kwargs...)
    εvp_ij = tensor_shear(plastic_strain_rate(p, τij, λ̇; kwargs...))
    # √(2/3 ε:ε); `doubledot` adds the plane-strain `zz` term for 2D tensors
    εvp = √(2 * doubledot(εvp_ij, εvp_ij) / 3)
    return εvp
end

# `∂Q∂τ` holds engineering shear strains, twice the tensor components.
@inline tensor_shear(ε::Union{NTuple{3}, SVector{3}}) = (ε[1], ε[2], ε[3] / 2)
@inline tensor_shear(ε::Union{NTuple{6}, SVector{6}}) = (ε[1], ε[2], ε[3], ε[4] / 2, ε[5] / 2, ε[6] / 2)

@inline plastic_strain_rate(p::AbstractPlasticity, τij, λ̇::Number; kwargs...) = ∂Q∂τ(p, τij; kwargs...) .* λ̇
#-------------------------------------------------------------------------

# Computational routines needed for computations with the MaterialParams structure
function compute_yieldfunction(s::AbstractMaterialParamsStruct, args)
    if isempty(s.Plasticity)
        return isempty(args) ? 0.0 : zero(typeof(args).types[1])  # return zero if not specified
    else
        return s.Plasticity[1](args)
    end
end

# add methods programmatically
for myType in (:DruckerPrager, :DruckerPrager_regularised, :DruckerPragerCap)
    @eval begin
        (p::$(myType))(args) = p(; args...)
        @inline ∂Q∂τ(p::$(myType), args, kwargs) = ∂Q∂τ(p, args; kwargs...)
        @inline ∂Q∂P(p::$(myType), args, kwargs) = ∂Q∂P(p, args; kwargs...)
        @inline ∂Q∂τII(p::$(myType), args, kwargs) = ∂Q∂τII(p, args; kwargs...)

        @inline ∂F∂P(p::$(myType), args, kwargs) = ∂F∂P(p, args; kwargs...)
        @inline ∂F∂λ(p::$(myType), args, kwargs) = ∂F∂λ(p, args; kwargs...)
        @inline ∂F∂τII(p::$(myType), args, kwargs) = ∂F∂τII(p, args; kwargs...)

        compute_yieldfunction(p::$(myType), args) = p(args)
        compute_εII(p::$(myType), args) = compute_εII(p, args.λ, args.τII, args)

        function compute_yieldfunction!(
                H::AbstractArray{_T, N}, p::$(myType){_T}, args
            ) where {_T, N}
            return compute_yieldfunction!(H, p; args...)
        end
    end
end

compute_yieldfunction(MatParam, arg, args...) = compute_param(compute_yieldfunction, MatParam, arg, args...)
compute_yieldfunction!(args...) = compute_param!(compute_yieldfunction, args...)
compute_plasticpotentialDerivative(MatParam, arg, args...) = compute_param(∂Q∂τ, MatParam, arg, args...)
@inline ∂Q∂τ(p::AbstractMaterialParamsStruct, args) = compute_plasticpotentialDerivative(p, args)
@inline ∂Q∂τ(MatParam, arg, args...) = compute_param(∂Q∂τ, MatParam, arg, args...)
@inline ∂Q∂τII(MatParam, arg, args...) = compute_param(∂Q∂τII, MatParam, arg, args...)

function compute_plasticpotentialDerivative(p::AbstractMaterialParamsStruct, args)
    return ∂Q∂τ(p.Plasticity[1], args)
end

@inline ∂Q∂P(MatParam, arg, args...) = compute_param(∂Q∂P, MatParam, arg, args...)

@inline function ∂Q∂P(p::AbstractMaterialParamsStruct, args)
    return ∂Q∂P(p.Plasticity[1], args)
end

@inline function ∂Q∂τII(p::AbstractMaterialParamsStruct, args)
    return ∂Q∂τII(p.Plasticity[1], args)
end

plastic_strain_rate(MatParam, arg, args...) = compute_param(plastic_strain_rate, MatParam, arg, args...)
plastic_strain(MatParam, arg, args...) = compute_param(plastic_strain, MatParam, arg, args...)

# `compute_param` hands a single phase's struct to `fn`
plastic_strain_rate(p::AbstractMaterialParamsStruct, τij, λ̇; kwargs...) = plastic_strain_rate(p.Plasticity[1], τij, λ̇; kwargs...)
plastic_strain(p::AbstractMaterialParamsStruct, τij, λ̇; kwargs...) = plastic_strain(p.Plasticity[1], τij, λ̇; kwargs...)
