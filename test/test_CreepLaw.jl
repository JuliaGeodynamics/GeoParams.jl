using Test, Statistics, ForwardDiff
using GeoParams, LaTeXStrings
import GeoParams: ntuple_idx

@testset "CreepLaw" begin

    #Make sure structs are isbits
    x = LinearViscous()
    @test isbits(x)
    @test param_info(x).Equation === L"$\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}$"
    @test sprint(show, x) == "Linear viscosity: η=1.0e20"
    @test isvolumetric(x) == false

    x = PowerlawViscous()
    @test isbits(x)
    @test sprint(show, x) == "Powerlaw viscosity: η0=1.0e18, n=2.0, ε0=1.0e-15 "
    @test param_info(x).Equation === L"$\tau_{II} = \eta_0 \dot{\varepsilon}_0 \left(\frac{\dot{\varepsilon}_{II}}{\dot{\varepsilon}_0}\right)^n$"

    x = ArrheniusType()
    @test isbits(x)
    @test param_info(x).Equation === L"$\tau_{ij} = 2 \eta_0 \exp\left(\frac{E_\eta}{T + T_O} - \frac{E_\eta}{T_\eta + T_O}\right) \dot{\varepsilon}_{ij}$"
    @test sprint(show, x) == "ArrheniusType: η0 = 1.0, E_η = 23.03, T_O = 1.0, T_η = 1.0"

    x = LinearMeltViscosity()
    @test isbits(x)
    @test param_info(x).Equation === L"$\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}; \eta=\eta_0 10^{A + \frac{B}{T - T_0}}$"
    @test sprint(show, x) == "Linear melt viscosity: η=1.0 Pa s * 10^(-9.6012 + (13374.0 K / (T - 307.8043 K)))"

    x = ViscosityPartialMelt_Costa_etal_2009()
    @test isbits(x)
    @test param_info(x).Equation === L"$Costa et al. (2009) effective viscosity parameterisation$"
    @test sprint(show, x) == "Viscosity of partially molten rocks (after Costa et al. [2009]) using melt viscosity: η=Linear melt viscosity: η=1.0 Pa s * 10^(-9.6012 + (13374.0 K / (T - 307.8043 K)))"

    x = GiordanoMeltViscosity()
    @test isbits(x)
    @test param_info(x).Equation === L"$\tau_{ij} = 2 \eta  \dot{\varepsilon}_{ij}; \eta=\eta_0 10^{AT + \frac{BT}{T - CT}}$"
    @test sprint(show, x) == "GiordanoMeltViscosity: η= 1.0 Pa s * 10^(AT + BT / (T - CT)) with Oxide Comp (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0)"

    x = HerschelBulkley()
    @test isbits(x)
    @test sprint(show, x) == "Hershel Bulkley viscosity: η0=1.0e24 Pa s, τ0=1.0e8 Pa, ηr=1.0e20 Pa s, n=3.0, Q=0.0 K, Tr=1273.0 K"
    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 1000km)

    # Define a linear viscous creep law ---------------------------------
    x1 = LinearViscous(; η = 1.0e18Pa * s)
    @test x1.η.val == 1.0e18

    x1_ND = LinearViscous(; η = 1.0e18Pa * s)
    @test isDimensional(x1_ND) == true
    x1_ND = nondimensionalize(x1_ND, CharUnits_GEO)                # check that we can nondimensionalize all entries within the struct
    @test isDimensional(x1_ND) == false
    @test x1_ND.η * 1.0 == 0.1
    x1_D = dimensionalize(x1_ND, CharUnits_GEO)                    # check that we can dimensionalize it again
    @test x1_D.η.val == 1.0e18

    # Given stress
    args = (;)
    ε_D = compute_εII(x1, 1.0e6Pa, args)
    @test ε_D == 5.0e-13 / s                      # dimensional input
    ε_ND = compute_εII(x1_ND, nondimensionalize(1.0e6Pa, CharUnits_GEO), args)
    @test ε_ND ≈ 0.5                            # non-dimensional
    @test ε_ND * CharUnits_GEO.strainrate ≈ ε_D   # check that non-dimensiional computations give the same results

    τ = [0.0; 0.0]
    compute_εII!(τ, x1_ND, [1.0e0; 2.0], args)
    @test τ == [5.0; 10.0]    # vector input

    # Given strainrate
    @test compute_τII(x1, 1.0e-13 / s, args) == 1.0e18 * 2 * 1.0e-13Pa       # dimensional input
    @test compute_τII(x1_ND, 1.0e0, args) == 0.2                   # non-dimensional
    ε = [0.0; 0.0]
    compute_τII!(ε, x1_ND, [1.0e0; 2.0], args)
    @test ε == [0.2; 0.4]     # vector input
    # -------------------------------------------------------------------

    # -------------------------------------------------------------------
    # Define powerlaw viscous rheology
    η0 = 10
    n = 2.3
    ε0 = 1
    x2 = PowerlawViscous(; η0 = 10, n = 2.3, ε0 = 1)

    τII = 1.0e0
    εII = 1.0e0

    (τII / η0)^(1 / n)
    @test compute_τII(x2, τII) == η0 * εII^n
    @test compute_εII(x2, εII) ≈ (τII / η0)^(1 / n)

    @test compute_viscosity_εII(x2, τII, (;)) == 5.0e0
    @test compute_viscosity_τII(x2, εII, (;)) == 1.3606693841876538

    @test dεII_dτII(x2, τII) ≈ ε0 * τII^((1 - n) / n) / (n * η0^(1 / n)) ≈ 0.15976791046681255
    @test dτII_dεII(x2, εII) ≈ n * ε0 * η0 * εII^(n - 1) * (1 / ε0)^n ≈ 23.0

    # regression with ε0 != 1 so that the ε0 factor in the derivatives is actually pinned
    xp = PowerlawViscous(; η0 = 2.0, n = 3.0, ε0 = 1.0e-15)
    @test dεII_dτII(xp, 5.0e5) ≈ (5.0e5 / (2.0 * 1.0e-15))^((1 - 3.0) / 3.0) / (3.0 * 2.0) ≈ 4.1997368329829155e-15
    @test dτII_dεII(xp, 2.0e-14) ≈ 3.0 * 1.0e-15 * 2.0 * (2.0e-14)^(3.0 - 1) * (1 / 1.0e-15)^3.0 ≈ 2399.999999999999

    x2 = PowerlawViscous()
    x2 = nondimensionalize(x2, CharUnits_GEO)
    @test NumValue(x2.ε0) == 0.001 # powerlaw

    # Given strainrate
    compute_τII(x1, 1.0e-13 / s, args)
    @test compute_τII(x1, 1.0e-13 / s, args) == 1.0e18 * 2 * 1.0e-13Pa       # dimensional input
    @test compute_τII(x1_ND, 1.0e0, args) == 0.2                   # non-dimensional
    @test [compute_τII(x1_ND, EII, args) for EII in (1.0e0, 2.0)] == [0.2; 0.4]     # vector input
    # -------------------------------------------------------------------

    # -------------------------------------------------------------------
    # Define powerlaw viscous rheology
    x2 = PowerlawViscous()
    x2 = nondimensionalize(x2, CharUnits_GEO)
    @test x2.ε0.val == 0.001                                 # powerlaw
    # -------------------------------------------------------------------

    # ArrheniusType rheology --------------------------------------------
    args = (;)
    x3 = ArrheniusType()
    # For a given temperature
    T = 1.0
    # and stress
    τ1 = 1.0
    #eps     =   compute_εII(x3,τ1;T,args)
    #@test   eps ≈ 0.5

    args = (T = T,)
    eps = compute_εII(x3, τ1, args)
    @test eps ≈ 0.5

    # and strain rate
    ε1 = 0.5
    tau = compute_τII(x3, ε1, args)
    @test tau ≈ 1.0
    # using a vector input ------------------
    T2 = [1.0; 0.9; 0.8]
    # and stress
    ε21 = [0.0; 0.0; 0.0]
    τ21 = [1.0; 0.8; 0.9]
    args = (T = T2,)
    compute_εII!(ε21, x3, τ21, args)
    # and strain rate
    τ22 = [0.0; 0.0; 0.0]
    ε22 = [0.5; 1.0; 0.2]
    compute_τII!(τ22, x3, ε22, args)
    # derivatives
    sol1 = dεII_dτII(x3, τ22)
    @test sol1 ≈ 0.5
    sol2 = dτII_dεII(x3, ε21)
    @test sol2 ≈ 2.0

    # Test melt viscosity ---------------------------------
    x1 = LinearMeltViscosity()
    @test  x1.B.val == 13374.0


    x1_D = LinearMeltViscosity(A = -8.159, B = 2.405e+4K, T0 = -430.9606K)   # Rhyolite
    @test isDimensional(x1_D) == true
    x1_ND = nondimensionalize(x1_D, CharUnits_GEO)                 # check that we can nondimensionalize all entries within the struct
    @test isDimensional(x1_ND) == false
    @test  NumValue(x1_ND.B) ≈ 18.890154341593682
    x1_D1 = dimensionalize(x1_ND, CharUnits_GEO)                    # check that we can dimensionalize it again
    @test  Value(x1_D.B) ≈ Value(x1_D1.B)

    # Given stress
    args_D = (; T = 700K)
    args_ND = (; T = nondimensionalize(700K, CharUnits_GEO))

    ε_D = compute_εII(x1_D, 1.0e6Pa, args_D)
    @test ε_D ≈ 3.916168662376774e-8 / s                      # dimensional input
    ε_ND = compute_εII(x1_ND, nondimensionalize(1.0e6Pa, CharUnits_GEO), args_ND)
    @test ε_ND ≈ 39161.68662376807                              # non-dimensional
    @test ε_ND * CharUnits_GEO.strainrate ≈ ε_D   # check that non-dimensiional computations give the same results

    ε = [0.0; 0.0]
    compute_εII!(ε, x1_ND, [1.0e6; 2.0e6], args_ND)
    @test ε ≈ [3.9161686623768066e11; 7.832337324753613e11]    # vector input

    # Given strainrate
    @test compute_τII(x1_D, 1.0e-13 / s, args_D) ≈ 2.553516169022932Pa      # dimensional input
    @test compute_τII(x1_ND, 1.0e-13, args_ND) ≈ 2.553516169022911e-19                  # non-dimensional

    ε = [0.0; 0.0]
    compute_τII!(ε, x1_ND, [1.0e0; 2.0], args_ND)
    @test ε ≈ [2.553516169022911e-6; 5.107032338045822e-6]     # vector input

    # With vector as input
    T = Vector(800.0:1400) * K
    η_basalt = zeros(size(T)) * Pas
    η_rhyolite = zeros(size(T)) * Pas
    x_basalt = LinearMeltViscosity()
    x_rhyolite = LinearMeltViscosity(A = -8.159, B = 2.405e+4K, T0 = -430.9606K)   # Rhyolite

    for i in eachindex(T)
        args_D = (; T = T[i])
        η_basalt[i] = compute_viscosity_τII(x_basalt, 1.0e6Pa, (; T = T[i]))
        η_rhyolite[i] = compute_viscosity_τII(x_rhyolite, 1.0e6Pa, (; T = T[i]))
    end

    args_D = (; T = 1000K)
    η_basalt1 = compute_viscosity_τII(x_basalt, 1.0e6Pa, args_D)
    @test η_basalt1 ≈ 5.2471745814062805e9Pa * s
    η_rhyolite1 = compute_viscosity_τII(x_rhyolite, 1.0e6Pa, args_D)
    @test η_rhyolite1 ≈ 4.445205243727607e8Pa * s
    # -------------------------------------------------------------------

    # Test effective viscosity of partially molten rocks -----------------
    x1_D = ViscosityPartialMelt_Costa_etal_2009(η = LinearMeltViscosity(A = -8.159, B = 2.405e+4K, T0 = -430.9606K))   # Rhyolite
    @test isDimensional(x1_D) == true
    x1_ND = nondimensionalize(x1_D, CharUnits_GEO)                 # check that we can nondimensionalize all entries within the struct
    @test isDimensional(x1_ND) == false
    @test  NumValue(x1_ND.η.B) ≈ 18.890154341593682
    x1_D1 = dimensionalize(x1_ND, CharUnits_GEO)                    # check that we can dimensionalize it again
    @test  Value(x1_D.η.B) ≈ Value(x1_D1.η.B)

    # Given stress
    args_D = (; T = 700K, ϕ = 0.5)
    args_ND = (; T = nondimensionalize(700K, CharUnits_GEO), ϕ = 0.5)

    ε_D = compute_εII(x1_D, 1.0e6Pa, args_D)
    @test ε_D ≈ 1.5692922423522311e-10 / s                      # dimensional input
    ε_ND = compute_εII(x1_ND, nondimensionalize(1.0e6Pa, CharUnits_GEO), args_ND)
    @test ε_ND ≈ 156.92922423522444                              # non-dimensional
    @test ε_ND * CharUnits_GEO.strainrate ≈ ε_D   # check that non-dimensiional computations give the same results

    ε = [0.0; 0.0]
    τ = [1.0e6; 2.0e6]
    args_ND1 = (; T = 1000 * ones(size(τ)), ϕ = 0.5 * ones(size(τ)))
    compute_εII!(ε, x1_D, τ, args_ND1)
    @test ε ≈ [0.00010088115562020609; 0.00020524008339727987]  # vector input
    @test ε ≈ [compute_εII(x1_D, τ[i], ntuple_idx(args_ND1, i)) for i in eachindex(τ)]

    # Given strainrate
    @test compute_τII(x1_D, 1.0e-13 / s, args_D) ≈ 643.9044043803415Pa      # dimensional input
    @test compute_τII(x1_ND, 1.0e-13, args_ND) ≈ 6.439046473382388e-17                  # non-dimensional

    ε = [0.0; 0.0]
    compute_τII!(ε, x1_ND, [1.0e0; 2.0], args_ND1)
    @test ε ≈ [3.65254588484434e-25, 7.305079089024537e-25]    # vector input

    x1_D = ViscosityPartialMelt_Costa_etal_2009()
    args_D = (; T = 1000K, ϕ = 0.5)
    ε_D = compute_εII(x1_D, 1.0e6Pa, args_D)
    @test ustrip(ε_D) ≈ 3.4537433628446676e-6
    η = compute_viscosity_τII(x1_D, 1.0e6Pa, args_D)
    @test  ustrip(η) ≈ 1.447704555523709e11

    @test dεII_dτII(x1_ND, 1.0e6, args_ND) ≈ 31884.63277076202
    @test dτII_dεII(x1_ND, 1.0e-15, args_ND) ≈ 0.0006439046473382388
    # -----

    # ----
    # Create plot
    T = Vector(800.0:1400) * K
    η_basalt = zeros(size(T)) * Pas
    η_basalt1 = zeros(size(T)) * Pas
    η_rhyolite = zeros(size(T)) * Pas
    ϕ_basalt = zeros(size(T))
    ϕ_rhyolite = zeros(size(T))
    x_basalt = ViscosityPartialMelt_Costa_etal_2009(η = LinearMeltViscosity())
    x_rhyolite = ViscosityPartialMelt_Costa_etal_2009(η = LinearMeltViscosity(A = -8.159, B = 2.405e+4K, T0 = -430.9606K))   # Rhyolite
    mf_basalt = MeltingParam_Smooth3rdOrder()
    mf_rhyolite = MeltingParam_Smooth3rdOrder(a = 3043.0, b = -10552.0, c = 12204.9, d = -4709.0)

    εII = 1.0e-5 / s
    for i in eachindex(T)
        args_D = (; T = T[i])
        ϕ_basalt[i] = compute_meltfraction(mf_basalt, (; T = T[i] / K))
        η_basalt[i] = compute_viscosity_εII(x_basalt, εII, (; ϕ = ϕ_basalt[i], T = T[i]))
        η_basalt1[i] = compute_viscosity_εII(x_basalt, 1.0e-3 / s, (; ϕ = ϕ_basalt[i], T = T[i]))
        ϕ_rhyolite[i] = compute_meltfraction(mf_rhyolite, (; T = T[i] / K))
        η_rhyolite[i] = compute_viscosity_εII(x_rhyolite, εII, (; ϕ = ϕ_rhyolite[i], T = T[i]))

    end
    @test mean(η_rhyolite) ≈ 1.2614388007523279e19Pas
    @test mean(η_basalt) ≈ 5.822731206904198e24Pas
    @test mean(η_basalt1) ≈ 8.638313729394237e21Pas

    #=
    using Plots
    plt1 = plot(ustrip.(T) .- 273.15, log10.(ustrip.(η_basalt)), xlabel="T [C]", ylabel="log10(η [Pas])", label="basalt, εII=1e-5/s")
    plot!(plt1, ustrip.(T) .- 273.15, log10.(ustrip.(η_basalt1)), label="basalt, εII=1e-3/s")
    plot!(plt1, ustrip.(T) .- 273.15, log10.(ustrip.(η_rhyolite)), label="rhyolite, εII=1e-5/s")

    plt2 = plot(ustrip.(T) .- 273.15, ϕ_basalt, xlabel="T [C]", ylabel="Melt fraction ϕ []", label="basalt")
    plot!(plt2, ustrip.(T) .- 273.15, ϕ_rhyolite, label="rhyolite")

    plot(plt1,plt2, layout=(2,1))
    =#

    # ----

    # Test melt viscosity from Giordano et al. (2008) ---------------------
    x1 = GiordanoMeltViscosity()
    @test  x1.AT.val == -4.55
    @test  x1.oxd_wt == (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0)

    x1_D = GiordanoMeltViscosity(oxd_wt = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0))   # Rhyolite
    @test isDimensional(x1_D) == true
    x1_ND = nondimensionalize(x1_D, CharUnits_GEO)                 # check that we can nondimensionalize all entries within the struct
    @test isDimensional(x1_ND) == false
    @test  NumValue(x1_ND.AT) == -4.55
    x1_D1 = dimensionalize(x1_ND, CharUnits_GEO)                    # check that we can dimensionalize it again
    @test  Value(x1_D.AT) ≈ Value(x1_D1.AT)

    # given Temp
    args_D = (; T = 1273K)
    args_ND = (; T = nondimensionalize(1273K, CharUnits_GEO))
    Tau_II = 1.0e6Pa
    ε_D = compute_εII(x1_D, Tau_II, args_D)
    @test ε_D ≈ 1630.1958046211573 / s                      # dimensional input
    ε_ND = compute_εII(x1_ND, nondimensionalize(Tau_II, CharUnits_GEO), args_ND)
    @test ε_ND ≈ 1.630195804621171e15
    @test ε_ND * CharUnits_GEO.strainrate ≈ ε_D                          # non-dimensional

    ε = [0.0; 0.0]
    τ = [1.0e6; 2.0e6]
    args_ND1 = (; T = 1000 * ones(size(τ)), ϕ = 0.5 * ones(size(τ)))
    compute_εII!(ε, x1_D, τ, args_ND1)
    @test ε ≈ [0.28267381865073904, 0.5653476373014781] rtol = 1.0e-5

    # Given strain rate
    @test compute_τII(x1_D, 1.0e-13 / s, args_D) ≈ 6.1342324472022e-11Pa rtol = 1.0e-5     # dimensional input
    @test compute_τII(x1_ND, 1.0e-13, args_ND) ≈ 6.134232447202149e-30 rtol = 1.0e-5                 # non-dimensional


    ε = [0.0; 0.0]
    compute_τII!(ε, x1_ND, [1.0e0; 2.0], args_ND1)
    @test ε ≈ [5.6932943851735906e-24, 1.1386588770347181e-23]    # vector input

    ## intermediate composition
    oxd_int = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0)
    x1_D_int = GiordanoMeltViscosity(oxd_wt = oxd_int)   # Rhyolite

    @test dεII_dτII(x1_ND, nondimensionalize(Tau_II, CharUnits_GEO), args_ND) ≈ 1.6301958046211708e16 rtol = 1.0e-5
    @test dεII_dτII(x1_D_int, Tau_II, args_D) ≈ 0.00010359976542338855 * inv(Pas) rtol = 1.0e-5
    @test dτII_dεII(x1_ND, ε, args_ND) ≈ 6.134232447202149e-17 rtol = 1.0e-5
    @test dτII_dεII(x1_D, 1.0e-15s^-1, args_D) ≈ 613.4232447202199Pas
    η_ref = dτII_dεII(x1_D_int, 1.0e-15s^-1, args_D) / 2
    @test log10(ustrip.(η_ref)) ≈ (3.68) rtol = 1.0e-2

    # mH2O kwarg: per-call melt water override --------
    # default (no mH2O) matches passing the struct's own frozen water content
    @test compute_εII(x1_D, Tau_II, args_D) == compute_εII(x1_D, Tau_II; T = 1273K, mH2O = x1_D.oxd_wt[9] / 100)
    # more water -> lower viscosity -> higher strain rate for the same stress
    ε_wet = compute_εII(x1_D, Tau_II; T = 1273K, mH2O = 0.05)
    @test ε_wet > ε_D
    # εII <-> τII round-trip with a shared mH2O override
    τ_back = compute_τII(x1_D, ε_wet; T = 1273K, mH2O = 0.05)
    @test τ_back ≈ Tau_II rtol = 1.0e-8
    # derivatives stay reciprocal under the same override
    @test dεII_dτII(x1_D, Tau_II; T = 1273K, mH2O = 0.03) * dτII_dεII(x1_D, ε_D; T = 1273K, mH2O = 0.03) ≈ 1.0 rtol = 1.0e-8
    # Quantity dispatch: mH2O must not be silently dropped via kwargs...
    @test compute_εII(x1_D, Tau_II; T = 1273K, mH2O = 0.05) != compute_εII(x1_D, Tau_II; T = 1273K)

    # Create plot
    T = Vector(700.0:1673) * K
    η_MORB = zeros(size(T)) * Pas
    η_intfels = zeros(size(T)) * Pas
    η_rhyolite = zeros(size(T)) * Pas
    η_MORB_scaled = zeros(size(T)) * Pas
    η_intfels_scaled = zeros(size(T)) * Pas
    η_rhyolite_scaled = zeros(size(T)) * Pas
    x_MORB = GiordanoMeltViscosity(oxd_wt = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0))   # Rhyolite
    x_int = GiordanoMeltViscosity(oxd_wt = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0))   # Rhyolite
    x_rhyolite = GiordanoMeltViscosity(oxd_wt = (76.38, 0.06, 11.59, 1.03, 0.36, 3.25, 2.44, 4.66, 3.0))   # Rhyolite
    x_MORB_scaled = GiordanoMeltViscosity(oxd_wt = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14, 1.0), η0 = 1.0e15Pas)   # Rhyolite
    x_int_scaled = GiordanoMeltViscosity(oxd_wt = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0), η0 = 1.0e15Pas)   # Rhyolite
    x_rhyolite_scaled = GiordanoMeltViscosity(oxd_wt = (76.38, 0.06, 11.59, 1.03, 0.36, 3.25, 2.44, 4.66, 3.0), η0 = 1.0e15Pas)   # Rhyolite

    εII = 1.0e5 / s
    for i in eachindex(T)
        args_D = (; T = T[i])
        η_MORB[i] = compute_viscosity_εII(x_MORB, εII, (; T = T[i]))
        η_intfels[i] = compute_viscosity_εII(x_int, εII, (; T = T[i]))
        η_rhyolite[i] = compute_viscosity_εII(x_rhyolite, εII, (; T = T[i]))
        η_MORB_scaled[i] = compute_viscosity_εII(x_MORB_scaled, εII, (; T = T[i]))
        η_intfels_scaled[i] = compute_viscosity_εII(x_int_scaled, εII, (; T = T[i]))
        η_rhyolite_scaled[i] = compute_viscosity_εII(x_rhyolite_scaled, εII, (; T = T[i]))
    end
    T_plots = 10000 ./ ustrip.(T)


    # Herschel-Bulkley viscosity (Regularized Bingham rheology)
    x1_D = HerschelBulkley()
    @test isDimensional(x1_D) == true
    @test x1_D.n == 3
    @test x1_D.η0.val == 1.0e24
    @test x1_D.τ0.val == 100.0e6
    @test x1_D.ηr.val == 1.0e20
    @test x1_D.Q.val == 0
    @test x1_D.Tr.val == 1273

    @test x1_D.η0.unit == Pas
    @test x1_D.τ0.unit == Pa
    @test x1_D.ηr.unit == Pas
    @test x1_D.Q.unit == K
    @test x1_D.Tr.unit == K

    x1_ND = nondimensionalize(x1_D, CharUnits_GEO)
    @test isDimensional(x1_ND) == false
    @test x1_ND.η0 * 1.0 == 1.0e5
    @test x1_ND.τ0 * 1.0 ≈ 10.0
    @test x1_ND.ηr * 1.0 == 1.0e1
    @test x1_ND.Q * 1.0 == 0.0
    @test x1_ND.Tr * 1.0 ≈ 1.0 rtol = 1.0e-3
    @test dimensionalize(x1_ND, CharUnits_GEO) == x1_D

    # below yield case - dimensional
    εt = 0.5e-20 * s^-1
    τ1273 = compute_τII(x1_D, εt, (; T = 1273.0K))

    @test ustrip(τ1273) ≈ 2 * x1_D.η0.val * ustrip(εt) rtol = 1.0e-4
    ε1273 = compute_εII(x1_D, τ1273, (; T = 1273.0K))
    @test εt ≈ ε1273 rtol = 1.0e-6 # see if we can recover the strain rate

    # below yield case - nondimensional
    εr = 0.5 * x1_ND.τ0 / x1_ND.η0 # yield strain rate
    εt = 1.0e-4 * εr # well below the yield

    τ1 = compute_τII(x1_ND, εt, (; T = 1.0))
    @test τ1 ≈ 2 * x1_ND.η0.val * ustrip(εt) rtol = 1.0e-4
    ε1 = compute_εII(x1_ND, τ1, (; T = 1.0))
    @test εt ≈ ε1 rtol = 1.0e-6 # see if we can revocer the strain rate

    εt = [1.0e-4 * εr; 1.0e-4 * εr]
    τ1 = [1.0e3, 1.0e3] # initialize τ1
    compute_τII!(τ1, x1_ND, εt, (; T = ones(size(εt))))
    @test τ1 ≈ [2 * x1_ND.η0.val * ustrip(εt[1]), 2 * x1_ND.η0.val * ustrip(εt[2])] rtol = 1.0e-4

    # above yield case, dimensional
    x1_D = HerschelBulkley(
        n = 3.0,
        η0 = 1.0e24Pa * s,
        τ0 = 100.0e6Pa,
        ηr = 1.0e20Pa * s,
        Q = 0.0K,
        Tr = 1273K,
    )

    εt = 0.5e-9 * s^-1
    εr = 0.5 * x1_D.τ0.val / x1_D.η0.val # yield strain rate

    η_approx = 0.5 * x1_D.τ0.val / ustrip(εt) + x1_D.ηr.val * (ustrip(εt) / εr)^(one(x1_D.n) / x1_D.n - 1)
    τ1273 = compute_τII(x1_D, εt; T = 1273.0K)
    ε1273 = compute_εII(x1_D, τ1273; T = 1273.0K)

    @test ustrip(τ1273) ≈ 2 * η_approx * ustrip(εt) rtol = 1.0e-6
    @test ε1273 ≈ εt rtol = 1.0e-6
    #
    #
    x1_ND = nondimensionalize(x1_D, CharUnits_GEO)
    εt_ND = nondimensionalize(εt, CharUnits_GEO)
    #
    τ1_ND = compute_τII(x1_ND, εt_ND; T = 1.0)
    ε1_ND = compute_εII(x1_ND, τ1_ND; T = 1.0)

    @test ε1_ND ≈ εt_ND rtol = 1.0e-6


    # derivative at the yield stress: dεII/dτII = 1 / (2 η0 f'(x)), f the residual in x = εII/εr
    let hb = HerschelBulkley(), τ0 = 1.0e8, η0 = 1.0e24, r = 1.0e-4
        x = compute_εII(hb, τ0; T = 1273.0) * 2η0 / τ0
        fx = exp(-x) * (1 + r * cbrt(x)) + (1 - exp(-x)) * r / (3 * cbrt(x)^2)
        @test ForwardDiff.derivative(t -> compute_εII(hb, t; T = 1273.0), τ0) ≈ 1 / (2η0 * fx)
        @test dεII_dτII(hb, τ0, (; T = 1273.0)) ≈ 1 / (2η0 * fx)
        ε = compute_εII(hb, 2τ0; T = 1273.0)
        @test dτII_dεII(hb, ε, (; T = 1273.0)) * dεII_dτII(hb, 2τ0, (; T = 1273.0)) ≈ 1

        # the local iteration of a series composite needs dεII_dτII of each element
        c = CompositeRheology(hb, LinearViscous(η = 1.0e21Pa * s))
        τ = compute_τII(c, 1.0e-14, (; T = 1273.0))
        @test compute_εII(hb, τ; T = 1273.0) + τ / 2.0e21 ≈ 1.0e-14
    end

    # temperature dependence test
    x1_Q = HerschelBulkley(
        n = 3.0,
        η0 = 1.0e24Pa * s,
        τ0 = 100.0e6Pa,
        ηr = 1.0e20Pa * s,
        Q = 63772.0K,   # E/R for olivine, E ≈ 530 kJ/mol
        Tr = 1273K,
    )

    # compute ηT at both temperatures analytically
    Q_val = 63772.0
    Tr_val = 1273.0
    T1_val = 1273.0   # reference temperature -> ηT = ηr
    T2_val = 1473.0   # higher temperature   -> ηT < ηr

    ηT1 = x1_Q.ηr.val * exp(Q_val * (1 / T1_val - 1 / Tr_val))  # = 1e20
    ηT2 = x1_Q.ηr.val * exp(Q_val * (1 / T2_val - 1 / Tr_val))  # << 1e20

    εr_Q = 0.5 * x1_Q.τ0.val / x1_Q.η0.val  # reference strain rate

    # --- above yield, dimensional ---
    εt_Q = 0.5e-9 * s^-1  # well above yield

    # at T = 1273K (reference): ηT = ηr, same as Q=0 case
    τ_T1 = compute_τII(x1_Q, εt_Q; T = T1_val * K)
    ε_T1 = compute_εII(x1_Q, τ_T1; T = T1_val * K)
    η_approx_T1 = 0.5 * x1_Q.τ0.val / ustrip(εt_Q) + ηT1 * (ustrip(εt_Q) / εr_Q)^(one(x1_Q.n) / x1_Q.n - 1)
    @test ustrip(τ_T1) ≈ 2 * η_approx_T1 * ustrip(εt_Q) rtol = 1.0e-6
    @test ε_T1 ≈ εt_Q rtol = 1.0e-6

    # at T = 1473K: ηT < ηr -> lower viscosity -> lower stress at same strain rate
    τ_T2 = compute_τII(x1_Q, εt_Q; T = T2_val * K)
    ε_T2 = compute_εII(x1_Q, τ_T2; T = T2_val * K)
    η_approx_T2 = 0.5 * x1_Q.τ0.val / ustrip(εt_Q) + ηT2 * (ustrip(εt_Q) / εr_Q)^(one(x1_Q.n) / x1_Q.n - 1)
    @test ustrip(τ_T2) ≈ 2 * η_approx_T2 * ustrip(εt_Q) rtol = 1.0e-6
    @test ε_T2 ≈ εt_Q rtol = 1.0e-6

    # monotonicity: higher T -> lower τII at same εII (thermal softening)
    @test ustrip(τ_T2) < ustrip(τ_T1)

    # monotonicity: higher T -> higher εII at same τII (thermal softening)
    τ_fixed = compute_τII(x1_Q, εt_Q; T = T1_val * K)
    ε_at_T1 = compute_εII(x1_Q, τ_fixed; T = T1_val * K)
    ε_at_T2 = compute_εII(x1_Q, τ_fixed; T = T2_val * K)
    @test ustrip(ε_at_T2) > ustrip(ε_at_T1)

    # nondimensional temperature dependence
    x1_Q_ND = nondimensionalize(x1_Q, CharUnits_GEO)
    εt_ND = nondimensionalize(εt_Q, CharUnits_GEO)
    T1_ND = nondimensionalize(T1_val * K, CharUnits_GEO)
    T2_ND = nondimensionalize(T2_val * K, CharUnits_GEO)

    τ_T1_ND = compute_τII(x1_Q_ND, εt_ND; T = T1_ND)
    τ_T2_ND = compute_τII(x1_Q_ND, εt_ND; T = T2_ND)

    # ND results should be consistent with dimensional results after rescaling
    @test ustrip(nondimensionalize(τ_T1, CharUnits_GEO)) ≈ τ_T1_ND rtol = 1.0e-6
    @test ustrip(nondimensionalize(τ_T2, CharUnits_GEO)) ≈ τ_T2_ND rtol = 1.0e-6

    # thermal softening should hold in ND as well
    @test τ_T2_ND < τ_T1_ND

    @testset "Herschel-Bulkley inverse where ηT exceeds η0" begin
        # with Q = 63772 K, ηT / η0 grows from 1e-4 at Tr to 1e66 at 300 K
        for T in (300.0, 700.0, 900.0, 1000.0, 1273.0, 1800.0), τ in (1.0, 5.0e7, 1.0e8, 1.0e8 + 1, 2.0e8, 5.0e9)
            ε = compute_εII(x1_Q, τ; T)
            @test compute_τII(x1_Q, ε; T) ≈ τ rtol = 1.0e-12
            @test dεII_dτII(x1_Q, τ; T) * dτII_dεII(x1_Q, ε; T) ≈ 1 rtol = 1.0e-6
            ε32 = compute_εII(x1_Q, Float32(τ); T)
            @test ε32 isa Float32
            # compared in stress: next to the yield stress the strain rate is ill-conditioned
            if ε > floatmin(Float32)
                @test compute_τII(x1_Q, Float64(ε32); T) ≈ Float32(τ) rtol = 1.0e-5
            else
                @test 0 <= ε32 <= floatmin(Float32)
            end
        end
        # ηT / η0 of order one and above, with the root next to x = εII / εr = 1
        for r in (0.1, 1.0, 10.0, 100.0), n in (0.5, 1.0, 1.5, 3.0, 10.0), t in (0.1, 0.9, 1.0, 2.0, 50.0, 300.0)
            hb = HerschelBulkley(; n, ηr = r * 1.0e24Pa * s)
            ε = compute_εII(hb, t * 1.0e8; T = 1273.0)
            @test compute_τII(hb, ε; T = 1273.0) ≈ t * 1.0e8 rtol = 1.0e-12
            @test dεII_dτII(hb, t * 1.0e8; T = 1273.0) * dτII_dεII(hb, ε; T = 1273.0) ≈ 1 rtol = 1.0e-6
        end
    end

    @testset "Herschel-Bulkley inverse next to the yield stress" begin
        # The plateau at τ0 leaves only the last bits of the stress to determine the strain rate.
        # Residual of consecutive stresses, in ulps of the stress and evaluated in extended precision
        function largest_residual(hb, τ, N)
            worst = 0.0
            for _ in 1:N
                x = 2 * big(compute_εII(hb, τ; T = oftype(τ, 1273))) * hb.η0.val / hb.τ0.val
                t = -expm1(-x) * (1 + big(hb.ηr.val) / hb.η0.val * x^(1 / big(hb.n)))
                worst = max(worst, Float64(abs(t * hb.τ0.val / τ - 1) / Base.eps(typeof(τ))))
                τ = nextfloat(τ)
            end
            return worst
        end
        for ηr in (1.0e13, 1.0e16, 1.0e20, 1.0e24), n in (1.0, 3.0)
            hb = HerschelBulkley(; n, ηr = ηr * Pa * s)
            @test largest_residual(hb, prevfloat(1.0f8, 1000), 2000) < 8
            @test largest_residual(hb, prevfloat(1.0e8, 1000), 2000) < 8
        end
        @test largest_residual(HerschelBulkley(), 1.0002f8, 2000) < 8
        @test largest_residual(HerschelBulkley(ηr = 1.0e13Pa * s), 1.0e8 * (1 + 3.0e-11), 2000) < 8
        # the derivative belongs to the strain rate that is returned
        for (hb, τ) in ((HerschelBulkley(), 1.0002587f8), (HerschelBulkley(ηr = 1.0e13Pa * s), 1.0e8 * (1 + 3.0e-11)))
            T = oftype(τ, 1273)
            @test dεII_dτII(hb, τ; T) * dτII_dεII(hb, compute_εII(hb, τ; T); T) ≈ 1 rtol = 1.0e-2
        end
    end

    @testset "Herschel-Bulkley in Float32" begin
        for ε in (1.0e-30, 1.0e-20, 1.0e-16, 1.0e-14, 1.0e-10), T in (900.0, 1273.0)
            for f in (compute_τII, dτII_dεII, GeoParams.compute_hb_viscosity_εII)
                y = f(x1_Q, Float32(ε); T = Float32(T))
                @test y isa Float32
                @test y ≈ f(x1_Q, Float64(Float32(ε)); T) rtol = 1.0e-4
            end
        end
    end

    @testset "Herschel-Bulkley with units" begin
        ε, τ = 1.0e-14, 2.0e8
        @test compute_εII(x1_Q, 200MPa; T = 1273K) ≈ compute_εII(x1_Q, τ; T = 1273.0) / s rtol = 1.0e-12
        @test compute_τII(x1_Q, uconvert(yr^-1, ε / s); T = 1273K) ≈ compute_τII(x1_Q, ε; T = 1273.0) * Pa rtol = 1.0e-12
        @test compute_τII(x1_Q, ε / s; T = 1000C) ≈ compute_τII(x1_Q, ε; T = 1273.15) * Pa rtol = 1.0e-12
        @test compute_εII(x1_Q, τ; T = 1000C) ≈ compute_εII(x1_Q, τ; T = 1273.15) rtol = 1.0e-12
        @test dεII_dτII(x1_Q, 200MPa; T = 1273K) ≈ dεII_dτII(x1_Q, τ; T = 1273.0) / (Pa * s) rtol = 1.0e-12
        @test dτII_dεII(x1_Q, ε / s; T = 1273K) ≈ dτII_dεII(x1_Q, ε; T = 1273.0) * Pa * s rtol = 1.0e-12
        @test unit(compute_εII(HerschelBulkley(τ0 = 100MPa), 200MPa; T = 1273K)) == s^-1
    end

    @testset "Herschel-Bulkley invalid parameters" begin
        for n in (0, -1, Inf, NaN)
            @test_throws "requires a finite n > 0" HerschelBulkley(; n)
        end
        @test_throws "requires a finite η0 > 0" HerschelBulkley(η0 = 0Pa * s)
        @test_throws "requires a finite τ0 > 0" HerschelBulkley(τ0 = 0Pa)
        @test_throws "requires a finite ηr > 0" HerschelBulkley(ηr = -1Pa * s)
        @test_throws "requires a finite Tr > 0" HerschelBulkley(Tr = 0K)
        @test_throws "requires a finite Q" HerschelBulkley(Q = Inf * K)
    end

    # fig = Figure(size = (800, 600))
    # ax = Axis(fig[1, 1], xlabel = "T [C]", ylabel = "log10(η [Pas])")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_MORB)), label = "MORB, εII=1e-5/s")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_intfels)), label = "Intermediate, εII=1e-5/s")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_rhyolite)), label = "Rhyolite, εII=1e-5/s")


    # Legend(fig[1, 2], ax)
    # fig

    # fig = Figure(size = (800, 600))
    # ax = Axis(fig[1, 1], xlabel = "T [C]", ylabel = "log10(η [Pas])")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_MORB_scaled)), label = "MORB_scaled, εII=1e-5/s, η0=1e15")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_intfels_scaled)), label = "Intermediate_scaled, εII=1e-5/s, η0=1e15")
    # lines!(ax, ustrip.(T) .- 273.15, log10.(ustrip.(η_rhyolite_scaled)), label = "Rhyolite_scaled, εII=1e-5/s, η0=1e15")
    # Legend(fig[1, 2], ax)
    # fig
    # fig2 = Figure(size = (800, 600))
    # ax = Axis(fig2[1, 1], xlabel = "10000/T(K)", ylabel = "log10(η [Pas])")
    # lines!(ax, T_plots, log10.(ustrip.(η_MORB)), label = "MORB, εII=1e-5/s")
    # lines!(ax, T_plots, log10.(ustrip.(η_intfels)), label = "Intermediate, εII=1e-5/s")
    # lines!(ax, T_plots, log10.(ustrip.(η_rhyolite)), label = "Rhyolite, εII=1e-5/s")
    # # Legend(fig2[1, 2], ax, merge = true, position=:rt)
    # Legend(fig2[1, 2], ax, position=:rt)
    # fig2


    @testset "melt viscosity creep-law paths" begin
        # τII at εII = 1e-15, T = 1100 K — regression values per parameterization
        expected_τ = Dict(
            :LinearMeltViscosity => 3.81963716676184e-8,
            :GiordanoMeltViscosity => 6.037654646933169e-11,
        )
        for a in (LinearMeltViscosity(), GiordanoMeltViscosity())
            @test sprint(show, a) isa String
            τ = compute_τII(a, 1.0e-15; T = 1100.0)
            @test τ ≈ expected_τ[nameof(typeof(a))] rtol = 1.0e-6
            @test compute_εII(a, τ; T = 1100.0) ≈ 1.0e-15 rtol = 1.0e-3   # round-trip
            @test dεII_dτII(a, τ; T = 1100.0) isa Number
            @test dτII_dεII(a, 1.0e-15; T = 1100.0) isa Number
        end

        # dimensional (Quantity) derivative dispatches for LinearMeltViscosity — regression values
        lmv = LinearMeltViscosity()
        @test ustrip(dεII_dτII(lmv, 1.0e6Pa; T = 1100.0K)) ≈ 2.618049716087998e-8 rtol = 1.0e-9
        @test ustrip(dτII_dεII(lmv, 1.0e-15 / s; T = 1100.0K)) ≈ 3.81963716676184e7 rtol = 1.0e-9

        # partial-melt viscosity wrapper (Costa et al. 2009)
        pm = ViscosityPartialMelt_Costa_etal_2009()
        @test isDimensional(pm) == true
        @test param_info(pm) isa MaterialParamsInfo
        @test sprint(show, pm) isa String
        @test isDimensional(GiordanoMeltViscosity()) == true
        @test isDimensional(LinearMeltViscosity()) == true
        # positional (melt-viscosity, ε0) constructor
        @test ViscosityPartialMelt_Costa_etal_2009(LinearMeltViscosity(), 1.0 / s) isa AbstractCreepLaw
    end

    @testset "constructors of melt viscosities" begin
        for (kw, msg) in (
                    ((; η0 = 0Pas), "requires a finite η0 > 0; got η0 = 0.0 Pa s"),
                    ((; η0 = -1Pas), "requires a finite η0 > 0"),
                    ((; η0 = Inf * Pas), "requires a finite η0 > 0"),
                ), Law in (LinearMeltViscosity, GiordanoMeltViscosity)
            @test_throws ArgumentError Law(; kw...)
            @test_throws msg Law(; kw...)
        end
        @test_throws "requires a finite A" LinearMeltViscosity(; A = NaN)
        @test_throws "requires a finite B" LinearMeltViscosity(; B = Inf * K)
        @test_throws "requires a finite T0" LinearMeltViscosity(; T0 = NaN * K)
        @test_throws "requires a finite η0 > 0" LinearMeltViscosity(-9.6, 1.3e4K, 300.0K, 0.0Pas)
        @test_throws "requires a finite AT" GiordanoMeltViscosity(; AT = NaN)

        # BT and CT follow from the composition
        @test_throws ArgumentError GiordanoMeltViscosity(; BT = 6000.0K)
        @test_throws "BT and CT are derived from the composition oxd_wt" GiordanoMeltViscosity(; CT = 500.0K)
        # laws rebuilt from their fields keep them
        g0 = GiordanoMeltViscosity(; η0 = 10Pas)
        @test GiordanoMeltViscosity(map(name -> getfield(g0, name), fieldnames(typeof(g0)))...) === g0
        CD = GEO_units()
        for g in (convert_precision(Float32, g0), dimensionalize(nondimensionalize(g0, CD), CD))
            @test Value(g.BT) ≈ Value(g0.BT) rtol = 1.0e-6
            @test Value(g.CT) ≈ Value(g0.CT) rtol = 1.0e-6
            @test compute_εII(g, 1.0e6Pa; T = 1273.0K) ≈ compute_εII(g0, 1.0e6Pa; T = 1273.0K) rtol = 1.0e-5
        end

        dry = (50.42, 1.53, 15.13, 9.81, 7.76, 11.35, 2.83, 0.14)
        for oxd_wt in (
                (-5.0, dry[2:8]..., 1.0), (NaN, dry[2:8]..., 1.0), (dry..., -1.0), (dry..., 100.5),
                ntuple(_ -> 0.0, 9), (ntuple(_ -> 0.0, 8)..., 5.0), dry, collect((dry..., 1.0)),
            )
            @test_throws ArgumentError GiordanoMeltViscosity(; oxd_wt)
            @test_throws "oxd_wt" GiordanoMeltViscosity(; oxd_wt)
        end
        @test_throws "MW" GiordanoMeltViscosity(; MW = ntuple(_ -> 0.0, 9))

        # concentrations may be integers
        ints = (50, 1, 15, 10, 8, 11, 3, 0, 1)
        g = GiordanoMeltViscosity(; oxd_wt = ints)
        @test g.oxd_wt === Float64.(ints)
        @test isbits(g)
        @test g === GiordanoMeltViscosity(; oxd_wt = Float64.(ints))
        @test GiordanoMeltViscosity(; oxd_wt = (50, 1.0, ints[3:9]...)) === g
        # the first eight oxides are normalized
        scaled = GiordanoMeltViscosity(; oxd_wt = (2 .* dry..., 1.0))
        @test NumValue(scaled.BT) ≈ NumValue(GiordanoMeltViscosity().BT)
        @test NumValue(scaled.CT) ≈ NumValue(GiordanoMeltViscosity().CT)
    end

    @testset "constructors of the partial melt viscosity" begin
        Costa = ViscosityPartialMelt_Costa_etal_2009
        for melt in (LinearMeltViscosity(), GiordanoMeltViscosity(), LinearViscous())
            @test Costa(melt) === Costa(; η = melt)
            @test Costa(melt, 2.0 / s) === Costa(; η = melt, ε0 = 2.0 / s)
            @test Costa(melt, 2 / s) === Costa(melt, GeoUnit(2.0 / s))
        end
        melt = LinearMeltViscosity()
        @test_throws MethodError Costa(melt, 1.0 / s, 2.0)
        @test_throws MethodError Costa(1.0 / s)
        @test_throws MethodError Costa(1.0 / s, melt)
        for ε0 in (0.0 / s, -1.0 / s, NaN / s, Inf / s)
            @test_throws ArgumentError Costa(; ε0)
            @test_throws "requires a finite ε0 > 0" Costa(melt, ε0)
        end
    end

    @testset "melt viscosities at and below the pole" begin
        funs = (compute_εII, compute_τII, dεII_dτII, dτII_dεII)
        laws = (LinearMeltViscosity(), GiordanoMeltViscosity(), GiordanoMeltViscosity(; AT = -12.0))
        CD = GEO_units()
        for a in laws, F in (Float64, Float32)
            pole = NumValue(a isa LinearMeltViscosity ? a.T0 : a.CT)
            Tp = F(pole) <= pole ? F(pole) : prevfloat(F(pole))
            for f in funs
                for T in (F(1), Tp / 2, Tp)
                    @test f(a, F(1.0e6); T) isa F
                    @test isnan(f(a, F(1.0e6); T))
                end
                @test isnan(f(a, F(1.0e6)))   # T = 1 if not given
                @test !isnan(f(a, F(1.0e6); T = Tp + F(50)))
                # a dual temperature takes the branch of its value
                d = ForwardDiff.Dual(F(pole / 2), one(F))
                @test isnan(ForwardDiff.value(f(a, F(1.0e6); T = d)))
                @test typeof(f(a, F(1.0e6); T = d)) === typeof(f(a, F(1.0e6); T = d + F(pole)))
            end
        end
        for a in laws
            pole = a isa LinearMeltViscosity ? a.T0 : a.CT
            @test isnan(ForwardDiff.derivative(T -> compute_εII(a, 1.0; T), pole.val))
            for T in (300.0K, 20.0C, pole.val * K)
                @test isnan(compute_εII(a, 1.0e6Pa; T))
                @test unit(compute_εII(a, 1.0e6Pa; T)) == s^-1
                @test isnan(compute_viscosity_τII(a, 1.0e6Pa, (; T)))
            end
            a_nd = nondimensionalize(a, CD)
            @test isnan(compute_τII(a_nd, 1.0; T = nondimensionalize(300.0K, CD)))
            @test isfinite(compute_τII(a_nd, 1.0; T = nondimensionalize(900.0K, CD)))
            @test isnan(compute_εII(ViscosityPartialMelt_Costa_etal_2009(a), 1.0e6; T = 300.0, ϕ = 0.7))
        end
        # the water content moves the pole
        g = GiordanoMeltViscosity()
        @test isfinite(compute_τII(g, 1.0; T = 550.0))
        @test isnan(compute_τII(g, 1.0; T = 550.0, mH2O = 0.0))
        # with AT < -6 the floor is reached above the pole
        @test dτII_dεII(laws[3], 1.0; T = 1600.0) ≈ 2.0e-6
        @test dτII_dεII(laws[3], 1.0; T = 1300.0) > 2.0e-6
    end

    @testset "units of melt viscosities" begin
        for a in (LinearMeltViscosity(), GiordanoMeltViscosity())
            τ, ε̇, T = 1.0e6, 1.0e-5, 1273.15
            for (f, x, u, v) in (
                    (compute_εII, τ, Pa, s^-1), (compute_τII, ε̇, s^-1, Pa),
                    (dεII_dτII, τ, Pa, Pa^-1 * s^-1), (dτII_dεII, ε̇, s^-1, Pa * s),
                )
                ref = f(a, x; T)
                @test ref isa Float64
                for Tq in (T * K, 1000.0C)
                    # a temperature with a unit goes with states with and without one
                    @test f(a, x; T = Tq) ≈ ref
                    @test f(a, x * u; T = Tq) ≈ ref * v
                    @test unit(f(a, x * u; T = Tq)) == v
                end
                @test_throws GeoParams.Unitful.DimensionError f(a, x * u; T)
            end
            @test unit(compute_εII(a, 1.0MPa; T = T * K)) == s^-1
            @test unit(dεII_dτII(a, 1.0MPa; T = T * K)) == Pa^-1 * s^-1
        end
    end

    @testset "melt water content per element" begin
        a = GiordanoMeltViscosity()
        x, T, mH2O = [1.0e6, 2.0e6, 3.0e6], [1200.0, 1300.0, 1400.0], [0.0, 0.01, 0.05]
        out = similar(x)
        compute_εII!(out, a, x; T, mH2O)
        @test out == [compute_εII(a, x[i]; T = T[i], mH2O = mH2O[i]) for i in eachindex(x)]
        compute_τII!(out, a, x; T = 1200.0, mH2O)
        @test out == [compute_τII(a, x[i]; T = 1200.0, mH2O = mH2O[i]) for i in eachindex(x)]
    end

    @testset "melt water content outside [0, 1]" begin
        a = GiordanoMeltViscosity()
        for f in (compute_εII, compute_τII, dεII_dτII, dτII_dεII), F in (Float32, Float64)
            for mH2O in F.((-0.01, -0.002, -1, 1.5, NaN, Inf))
                @test isnan(@inferred f(a, F(1); T = F(1273), mH2O))
                @test isnan(f(a, F(1); T = F(1273), mH2O = ForwardDiff.Dual(mH2O, one(F))))
            end
            for mH2O in F.((0, 0.5, 1))
                @test isfinite(@inferred f(a, F(1); T = F(1273), mH2O))
            end
        end
        @test isnan(compute_εII(a, 1.0e6Pa; T = 1273K, mH2O = -0.01))
        out = zeros(2)
        compute_εII!(out, a, [1.0e6, 1.0e6]; T = 1273.0, mH2O = [0.01, 1.5])
        @test isfinite(out[1]) && isnan(out[2])
    end

    @testset "melt viscosity without a temperature" begin
        basalt, rhyolite = LinearMeltViscosity(), LinearMeltViscosity(; A = -8.159, B = 2.405e4K, T0 = -430.9606K)
        giordano = GiordanoMeltViscosity()
        @test isnan(compute_τII(basalt, 1.0)) && isnan(compute_τII(giordano, 1.0))
        @test isfinite(compute_τII(rhyolite, 1.0))
        @test isfinite(compute_τII(giordano, 1.0; mH2O = 0.5))
        for a in (basalt, giordano)
            a_nd = nondimensionalize(a, GEO_units())
            @test compute_τII(a_nd, 1.0) == compute_τII(a_nd, 1.0; T = 1.0) < Inf
        end
    end

    @testset "no melt stress at zero strain rate" begin
        for a in (LinearMeltViscosity(), GiordanoMeltViscosity()), F in (Float32, Float64)
            pole = NumValue(a isa LinearMeltViscosity ? a.T0 : a.CT)
            T = F(pole + 1)
            @test dτII_dεII(a, zero(F); T) == Inf
            @test (@inferred compute_τII(a, zero(F); T)) === zero(F)
            @test compute_τII(a, zero(F) / s; T = T * K) === zero(F) * Pa
            @test compute_τII(a, F(1.0e-10); T) == Inf
            @test ForwardDiff.derivative(ε -> compute_τII(a, ε; T), zero(F)) == Inf
            # the viscosity is not defined below the pole
            @test isnan(compute_τII(a, zero(F); T = F(pole - 1)))
        end
    end

    @testset "derivatives of melt viscosities" begin
        D = ForwardDiff.derivative
        for a in (LinearMeltViscosity(), GiordanoMeltViscosity()), T in (700.0, 1273.0, 1600.0)
            @test D(τ -> compute_εII(a, τ; T), 1.0e6) ≈ dεII_dτII(a, 1.0e6; T)
            @test D(ε -> compute_τII(a, ε; T), 1.0e-5) ≈ dτII_dεII(a, 1.0e-5; T)
            @test compute_εII(a, compute_τII(a, 1.0e-5; T); T) ≈ 1.0e-5
            B, T0 = a isa LinearMeltViscosity ? (a.B, a.T0) : (a.BT, a.CT)
            @test D(t -> log(compute_τII(a, 1.0; T = t)), T) ≈ -log(10) * NumValue(B) / (T - NumValue(T0))^2
        end
        # at the stored water content, where BT and CT are not recomputed for plain numbers
        a = GiordanoMeltViscosity()
        f(w) = compute_τII(a, 1.0; T = 1273.0, mH2O = w)
        @test D(f, 0.01) ≈ (f(0.01 + 1.0e-6) - f(0.01 - 1.0e-6)) / 2.0e-6 rtol = 1.0e-6
    end

    @testset "Creep-law apparatus correction factors" begin
        # (FT, FE) regression values per experimental apparatus
        expected = (
            GeoParams.AxialCompression => (1.7320508075688772, 1.1547005383792517),
            GeoParams.SimpleShear => (2.0, 2.0),
            GeoParams.Invariant => (1.0, 1.0),
        )
        for (app, ref) in expected
            FT, FE = GeoParams.CorrectionFactor(DislocationCreep(; Apparatus = app))
            @test FT ≈ ref[1] rtol = 1.0e-12
            @test FE ≈ ref[2] rtol = 1.0e-12
        end
    end

    @testset "Creep-law inverse and derivative consistency" begin
        args = (T = 1500.0, P = 1.0e9, f = 1.0, d = 1.0e-3)
        uargs = (T = 1500.0K, P = 1.0e9Pa, f = 1.0NoUnits, d = 1.0e-3m)
        laws = (
            PowerlawViscous(; η0 = 2.0, n = 3.0, ε0 = 1.0e-15),
            DislocationCreep(; n = 3.5NoUnits, r = 1.2NoUnits, A = 1.0e-16Pa^(-3.5) / s),
            DiffusionCreep(; n = 1NoUnits),
            DiffusionCreep(; n = 3NoUnits, A = 1.5e6Pa^(-3) / s * m^3),
            GrainBoundarySliding(),
            PeierlsCreep(),
        )
        τII = 1.0e6
        for v in laws
            εII = compute_εII(v, τII, args)
            @test compute_τII(v, εII, args) ≈ τII
            @test dεII_dτII(v, τII, args) ≈ ForwardDiff.derivative(x -> compute_εII(v, x, args), τII)
            @test dτII_dεII(v, εII, args) ≈ ForwardDiff.derivative(x -> compute_τII(v, x, args), εII)
        end
        # the unitful methods must agree with the numeric ones
        for v in laws[2:end]
            εII = compute_εII(v, τII, args)
            @test ustrip(upreferred(compute_εII(v, τII * Pa; uargs...))) ≈ εII
            @test ustrip(upreferred(compute_τII(v, εII / s; uargs...))) ≈ τII
            @test ustrip(upreferred(dεII_dτII(v, τII * Pa; uargs...))) ≈ dεII_dτII(v, τII, args)
            @test ustrip(upreferred(dτII_dεII(v, εII / s; uargs...))) ≈ dτII_dεII(v, εII, args)
        end
        npc = NonLinearPeierlsCreep()
        @test ustrip(upreferred(dεII_dτII(npc, 1.0e9Pa; T = 1500.0K))) ≈ dεII_dτII(npc, 1.0e9, (; T = 1500.0))
        # removing the tensor correction must keep the gas constant
        for v in (DislocationCreep(; R = 8.0J / mol / K), DiffusionCreep(; R = 8.0J / mol / K))
            @test remove_tensor_correction(v).R.val == 8.0
        end
    end
end

@testset "Power-law and Arrhenius viscosity" begin
    arrhenius = ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 6.0e4K, T_O = 0K, T_η = 1273K)

    @testset "power-law derivatives" begin
        for n in (0.3, 1.0, 2.0, 3.0, 5.0, 30.0), T in (Float64, Float32)
            law = PowerlawViscous(; n)
            for ε in (0.0, 1.0e-15, 1.0e-14)
                @test dτII_dεII(law, T(ε)) isa T
                expected = ForwardDiff.derivative(x -> compute_τII(law, x), ε)
                @test dτII_dεII(law, T(ε)) ≈ T(expected) rtol = 1.0e-4
            end
            @test dεII_dτII(law, T(1.0e6)) ≈ ForwardDiff.derivative(x -> compute_εII(law, x), 1.0e6) rtol = 1.0e-4
        end
    end

    @testset "power law in-place" begin
        law = PowerlawViscous(; n = 0.5)
        ε = [0.0, 1.0e-15, 3.0e-14]
        τ = zeros(3)
        compute_τII!(τ, law, ε)
        @test τ == compute_τII.(Ref(law), ε)
        ε2 = zeros(3)
        compute_εII!(ε2, law, τ, (; T = 1.0e3))
        @test ε2 ≈ ε rtol = 1.0e-12
    end

    @testset "units" begin
        law = PowerlawViscous(; n = 0.3)
        τ, ε = 1.0e6, 1.0e-14
        for (l, args, uargs) in ((law, (;), (;)), (arrhenius, (; T = 1273.15), (; T = 1000C)))
            @test compute_εII(l, 1.0MPa; uargs...) ≈ compute_εII(l, τ; args...) / s rtol = 1.0e-12
            @test compute_τII(l, uconvert(yr^-1, ε / s); uargs...) ≈ compute_τII(l, ε; args...) * Pa rtol = 1.0e-12
            @test dεII_dτII(l, 1.0MPa; uargs...) ≈ dεII_dτII(l, τ; args...) / (Pa * s) rtol = 1.0e-12
            @test dτII_dεII(l, uconvert(yr^-1, ε / s); uargs...) ≈ dτII_dεII(l, ε; args...) * Pa * s rtol = 1.0e-12
        end
        @test compute_εII(arrhenius, 1.0e6Pa) == compute_εII(arrhenius, 1.0e6Pa; T = 1K)
        # a stress without a unit takes a temperature without a unit
        @test_throws "not dimensionally compatible" compute_εII(arrhenius, 1.0e6; T = 1300K)
    end

    @testset "Float32" begin
        # η = 4e39 Pa s at 500 K, and (1 / ε0)^n, are outside the range of Float32
        steep = ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 3.7e4K, T_O = 0K, T_η = 1273K)
        @test compute_εII(steep, 1.0f6; T = 500.0f0) ≈ compute_εII(steep, 1.0e6; T = 500.0) rtol = 1.0e-4
        @test compute_τII(steep, 1.0f-14; T = 500.0f0) ≈ compute_τII(steep, Float64(1.0f-14); T = 500.0) rtol = 1.0e-4
        for law in (steep, PowerlawViscous(; n = 3)), f in (compute_εII, compute_τII, dεII_dτII, dτII_dεII)
            x = f in (compute_εII, dεII_dτII) ? 1.0f6 : 1.0f-14
            y = @inferred f(law, x; T = 1200.0)
            @test y isa Float32
            @test y ≈ f(law, Float64(x); T = 1200.0) rtol = 1.0e-4
            allocated(f, law, x) = @allocated f(law, x; T = 1200.0)
            allocated(f, law, x)
            @test allocated(f, law, x) == 0
        end
    end

    @testset "invalid parameters" begin
        for v in (0, -1, Inf, NaN)
            @test_throws "PowerlawViscous requires a finite n > 0" PowerlawViscous(; n = v)
            @test_throws "PowerlawViscous requires a finite η0 > 0" PowerlawViscous(; η0 = v * Pa * s)
            @test_throws "PowerlawViscous requires a finite ε0 > 0" PowerlawViscous(; ε0 = v / s)
            @test_throws "ArrheniusType requires a finite η0 > 0" ArrheniusType(; η0 = v)
        end
        @test_throws "ArrheniusType requires a finite E_η" ArrheniusType(; E_η = Inf)
        @test_throws "ArrheniusType requires a finite T_O" ArrheniusType(; T_O = NaN)
        @test_throws "ArrheniusType requires a finite T_η" ArrheniusType(; T_η = Inf)
        @test_throws "ArrheniusType requires T_η + T_O > 0" ArrheniusType(; T_O = -1.0)
        @test_throws "ArrheniusType requires T_η + T_O > 0" ArrheniusType(1.0, 23.03, -2.0, 1.0)
        @test ArrheniusType(; T_O = 0, T_η = 1, E_η = 0) isa ArrheniusType
    end
end

@testset "in-place laws honor per-element P, T, f" begin
    a = SetDislocationCreep(GeoParams.Dislocation.dry_olivine_Hirth_2003)
    τ = fill(1.0e6, 4)
    P = [1.0e8, 2.0e8, 3.0e8, 4.0e8]
    T = [800.0, 1000.0, 1200.0, 1400.0]
    f = [1.0, 2.0, 3.0, 4.0]

    ε = zeros(4)
    compute_εII!(ε, a, τ; P = P, T = T, f = f)
    @test ε == [compute_εII(a, τ[i]; P = P[i], T = T[i], f = f[i]) for i in eachindex(ε)]

    # a scalar stands in for a uniform array
    ε_mixed = zeros(4)
    compute_εII!(ε_mixed, a, τ; P = P, T = T, f = 1.0)
    @test ε_mixed == [compute_εII(a, τ[i]; P = P[i], T = T[i], f = 1.0) for i in eachindex(ε_mixed)]

    # an array that does not match the destination is rejected, in either direction
    @test_throws DimensionMismatch compute_εII!(ε, a, τ; T = ones(5))
    @test_throws DimensionMismatch compute_εII!(ε, a, τ; T = ones(2))
    @test_throws DimensionMismatch compute_εII!(ε, a, ones(5); T = 1.0e3)
end

@testset "ArrheniusType and HerschelBulkley with units" begin
    arrhenius = ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 6.0e4K, T_O = 0.0K, T_η = 1273.0K)
    for law in (arrhenius, HerschelBulkley())
        @test compute_εII(law, 1.0MPa; T = 1000.0K) ≈ compute_εII(law, 1.0e6Pa; T = 1000.0K)
        @test unit(@inferred(compute_εII(law, 1.0MPa; T = 1000.0K))) == s^-1
        @test dεII_dτII(law, 1.0MPa; T = 1000.0K) ≈ dεII_dτII(law, 1.0e6Pa; T = 1000.0K)
        @test unit(@inferred(dεII_dτII(law, 1.0MPa; T = 1000.0K))) == Pa^-1 * s^-1
        # the default temperature is that of the scalar functions, 1 K
        T = law isa HerschelBulkley ? (;) : (; T = 1.0K)
        τ, ε = [1.0e6, 2.0e6]Pa, zeros(2) / s
        compute_εII!(ε, law, τ)
        @test ε == compute_εII.(Ref(law), τ; T...)
        compute_τII!(τ, law, [0.0, 1.0e-15] / s)
        @test isequal(τ, compute_τII.(Ref(law), [0.0, 1.0e-15] / s; T...))
    end
    # plain numbers keep the plain default
    ε = zeros(Float32, 1)
    compute_εII!(ε, ArrheniusType(), [1.0f0])
    @test ε[1] == compute_εII(ArrheniusType(), 1.0f0)
end

@testset "ArrheniusType: no stress at zero strain rate" begin
    law = ArrheniusType(; η0 = 1.0e20Pa * s, E_η = 6.0e4K, T_O = 0.0K, T_η = 1273.0K)
    alloc(law, ε, T) = @allocated compute_τII(law, ε; T)
    for T in (50.0, 300.0, 1000.0), R in (Float32, Float64)
        @test @inferred(compute_τII(law, zero(R); T = R(T))) === zero(R)
        alloc(law, zero(R), R(T))
        @test alloc(law, zero(R), R(T)) == 0
        # the slope 2η, which overflows at 50 K
        @test ForwardDiff.derivative(ε -> compute_τII(law, ε; T = R(T)), zero(R)) == dτII_dεII(law, zero(R); T = R(T))
        @test ForwardDiff.derivative(T -> compute_τII(law, zero(R); T), R(T)) == 0
    end
    @test compute_τII(law, 0.0 / s; T = 50.0K) === 0.0Pa
    @test compute_τII(law, 1.0e-15; T = 50.0) == Inf
end

@testset "units of the power-law creep results" begin
    G = GeoParams
    functions = (
        (compute_εII, 1.0e8, Pa, s^-1), (compute_τII, 1.0e-15, s^-1, Pa),
        (dεII_dτII, 1.0e8, Pa, Pa^-1 * s^-1), (dτII_dεII, 1.0e-15, s^-1, Pa * s),
    )
    database(M, L) = [
        first(getfield(M, name)()) for name in names(M; all = true)
            if !startswith(string(name), "#") && getfield(M, name) isa Function &&
            hasmethod(getfield(M, name), Tuple{}) && name ∉ (:eval, :include) && first(getfield(M, name)()) isa L
    ]
    # `f` is a pressure, except in laws whose `A` has the unit of a law without fugacity: a water content.
    function fugacity_unit(law)
        pressures = -only(d.power for d in typeof(G.Unitful.dimension(law.A.unit)).parameters[1] if G.Unitful.name(d) == :Mass)
        return isapprox(pressures, law.n.val + law.r.val; atol = 1.0e-6) ? Pa : NoUnits
    end

    @testset "$(nameof(L))" for (M, L, transform, N) in (
            (G.Dislocation, DislocationCreep, Transform_DislocationCreep, 75),
            (G.Diffusion, DiffusionCreep, Transform_DiffusionCreep, 23),
            (G.GBS, GrainBoundarySliding, Transform_GrainBoundarySliding, 6),
        )
        laws = database(M, L)
        @test length(laws) >= N
        problems = String[]
        for raw in laws
            si = transform(raw)
            args = (; T = 1500.0, P = 1.0e8, d = 1.0e-3, f = 1.0e6)
            uf = hasproperty(raw, :r) ? fugacity_unit(raw) : NoUnits
            uargs = (; T = 1500.0K, P = 1.0e8Pa, d = 1.0e-3m, f = 1.0e6 * uf)
            for law in (raw, si), (f, x, ux, uy) in functions
                y = f(law, x * ux; uargs...)
                unit(y) == uy && isapprox(ustrip(uconvert(uy, y)), f(si, x; args...); rtol = 1.0e-12) ||
                    push!(problems, "$f of $(unsafe_string(raw.Name)): unit $(unit(y) == uy)")
            end
        end
        @test isempty(problems)
    end

    @testset "Float32" begin
        for law in (
                DislocationCreep(; n = 2.9f0NoUnits, A = 1.5f-20Pa^(-29 // 10) / s, E = 4.76f5J / mol, V = 6.0f-6m^3 / mol, R = 8.3145f0J / mol / K),
                SetDislocationCreep(G.Dislocation.diabase_Caristan_1982),
            )
            for (f, x, ux, uy) in functions
                y = f(law, Float32(x) * ux; T = 1500.0f0K, P = 0.0f0Pa)
                @test unit(y) == uy
                @test ustrip(y) isa Float32
                @test ustrip(y) ≈ f(law, x; T = 1500.0, P = 0.0) rtol = 1.0e-4
            end
        end
    end

    @testset "inconsistent units" begin
        uargs = (; T = 1500.0K, P = 0.0Pa)
        laws = (
            DislocationCreep(; Name = "wrong", n = 3, A = 1.0e-20Pa^-2 / s),
            DiffusionCreep(; Name = "wrong", n = 1, p = -3, A = 1.0e-20Pa^-1 * m^2 / s),
            GrainBoundarySliding(; Name = "wrong", n = 3, p = -2, A = 1.0e-20Pa^-3 * m^3 / s),
        )
        for law in laws, (f, x, ux, _) in functions
            @test_throws "$(nameof(typeof(law))) \"wrong\" gives a result of dimension" f(law, x * ux; uargs...)
            @test_throws ArgumentError f(law, x * ux; uargs...)
        end
        # an exponent that differs from that in the unit of `A` by a digit of the literature values
        law = DislocationCreep(; n = 3.05, A = 1.0e-20Pa^-3.04 / s)
        @test_throws "check the units" compute_εII(law, 1.0e8Pa; uargs...)
    end
end
