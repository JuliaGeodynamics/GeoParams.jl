using Test
using GeoParams
using StaticArrays
import ForwardDiff as FD
@testset "EnergyParameters.jl" begin

    # This tests the MaterialParameters structure
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 10km)

    # Heat capacity ---------

    # Constant heat capacity
    Cp1 = ConstantHeatCapacity()
    info = param_info(Cp1)
    @test isbits(Cp1)
    @test Cp1.Cp.val == 1050.0
    @test GeoParams.get_Cp(Cp1) == 1050.0

    Cp1_nd = Cp1
    Cp1_nd = nondimensionalize(Cp1_nd, CharUnits_GEO)
    @test Cp1_nd.Cp.val ≈ 1.3368075000000002e22
    @test compute_heatcapacity(Cp1_nd) ≈ 1.3368075000000002e22  # compute
    @test compute_heatcapacity(Cp1_nd, (random_name = 1,)) ≈ 1.3368075000000002e22  # compute

    # Temperature-dependent heat capacity
    # dimensional
    T = 250.0:100:1250
    Cp2 = T_HeatCapacity_Whittington()
    Cp = similar(T)
    @test isbits(Cp2)
    args = (; T = T)
    compute_heatcapacity!(Cp, Cp2, args)
    @test sum(Cp) ≈ 11667.035717418683
    @test GeoParams.get_Tcutoff(Cp2) == 846.0

    FD.derivative(x -> compute_heatcapacity(Cp2, (; T = x)), T[1]) == 3.2721616015871584

    # nondimensional
    Cp2_nd = T_HeatCapacity_Whittington()
    Cp2_nd = nondimensionalize(Cp2_nd, CharUnits_GEO)
    T_nd = Float64.(T * K / CharUnits_GEO.Temperature)
    Cp_nd = similar(T)
    args = (; T = T_nd)
    compute_heatcapacity!(Cp_nd, Cp2_nd, args)
    @test sum(Cp_nd) ≈ 1.4853886523631602e23

    # Dimensionalize again and double-check the results
    @test sum(abs.(ustrip.(Cp_nd * CharUnits_GEO.heatcapacity) - Cp)) < 1.0e-11

    # heat capacity
    Cp3 = Vector_HeatCapacity(Cp = fill(1500.0, 100))
    index = fill(10, size(T))
    args = (; index = index)
    Cp = zero(T)
    @test compute_heatcapacity(Cp3, index = 10) == 1500.0

    # show / param_info for every heat-capacity type + the vararg compute form
    @test occursin("heat capacity", sprint(show, ConstantHeatCapacity()))
    @test param_info(T_HeatCapacity_Whittington()) isa MaterialParamsInfo
    @test sprint(show, T_HeatCapacity_Whittington()) isa String
    lhc = Latent_HeatCapacity()
    @test param_info(lhc) isa MaterialParamsInfo
    @test sprint(show, lhc) isa String
    # positional (Cp, Q_L) convenience constructor — the GeoParams vararg idiom
    @test NumValue(Latent_HeatCapacity(T_HeatCapacity_Whittington(), 500.0e3J / kg).Q_L) == 500.0e3
    @test param_info(Cp3) isa MaterialParamsInfo
    @test sprint(show, Cp3) isa String
    @test compute_heatcapacity(ConstantHeatCapacity(), (;)) isa Number   # vararg form

    # compute_heatcapacity!(Cp, Cp3, args)

    # TP-dependent conductivity for different predefines cases
    T = Vector{Float64}(250:100:1250)
    P = 1.0e6 * ones(size(T)) / ustrip(uconvert(Pa, 1MPa))  # must be in MPa!
    List = "LowerCrust", "Mantle", "OceanicCrust", "UpperCrust"
    Sol_kT = 20.55712932736763, 28.700405819019323, 20.55712932736763, 19.940302462417037
    for i in eachindex(List)
        k_TP = Set_TP_Conductivity(List[i])
        k = compute_conductivity(k_TP, P, T)         # note that P must be in MPa
        @test sum(k) ≈ Sol_kT[i]

        k_TP_nd = deepcopy(k_TP)
        k_TP_nd = nondimensionalize(k_TP_nd, CharUnits_GEO)
        T_nd = Float64.(ustrip.(T / CharUnits_GEO.Temperature))
        P_nd = Float64.(ustrip(P / CharUnits_GEO.stress))
        k_nd = compute_conductivity(k_TP_nd, P_nd, T_nd)

        @test ustrip(sum(abs.(ustrip.(k_nd * CharUnits_GEO.conductivity) - k))) < 1.0e-11
    end

    # Test TP_Conductivity constructor directly
    k_TP_direct = Set_TP_Conductivity("Mantle")
    @test isbits(k_TP_direct)
    @test k_TP_direct.Name == ('M', 'a', 'n', 't', 'l', 'e')

    tp_name = Tuple("UpperCrust")
    k_tp_tuple = TP_Conductivity(tp_name, 0.64Watt / K / m, 807Watt / m, 77K, 0 / MPa)
    @test k_tp_tuple isa TP_Conductivity
    @test k_tp_tuple.Name == tp_name
    @test (typeof(k_tp_tuple.a.val) == typeof(k_tp_tuple.b.val)) &&
        (typeof(k_tp_tuple.b.val) == typeof(k_tp_tuple.c.val)) &&
        (typeof(k_tp_tuple.c.val) == typeof(k_tp_tuple.d.val))

    k_tp_kw = TP_Conductivity(; Name = "UpperCrust", a = 0.64Watt / K / m, b = 807Watt / m, c = 77GeoParams.K, d = 0 / MPa)
    @test k_tp_kw isa TP_Conductivity
    # Test with different rock types
    for name in ["LowerCrust", "Mantle", "OceanicCrust", "UpperCrust"]
        k_TP_test = Set_TP_Conductivity(name)
        @test isbits(k_TP_test)
        @test length(k_TP_test.Name) == length(name)
    end

    # TP_Conductivity array call: d ≠ 0 branch + size-mismatch error guard
    k_mantle = Set_TP_Conductivity("Mantle")   # d ≠ 0
    Parr = fill(1.0e9, 4)
    Tarr = fill(1000.0, 4)
    karr = k_mantle(Parr, Tarr)
    @test length(karr) == 4 && all(isfinite, karr)
    @test_throws ErrorException k_mantle(fill(1.0e9, 3), fill(1000.0, 4))  # size(P) != size(T)

    # Dimensional (Quantity-array) conductivity paths: an array of Quantities is not
    # itself a Quantity, so these exercise the `eltype(T) <: Quantity` branches.
    wh_arr = T_Conductivity_Whittington()
    @test wh_arr([500.0, 1000.0]) ≈ ustrip.(wh_arr([500.0, 1000.0]K))      # unitless matches dimensional magnitude
    @test eltype(wh_arr([500.0, 1000.0]K)) <: Quantity
    whp_arr = T_Conductivity_Whittington_parameterised()
    @test eltype(whp_arr([600.0, 700.0]K)) <: Quantity
    @test eltype(k_mantle(Parr * Pa, Tarr * K)) <: Quantity                # TP dimensional, d ≠ 0
    k_uppercrust = Set_TP_Conductivity("UpperCrust")                        # d == 0
    @test eltype(k_uppercrust(Parr * Pa, Tarr * K)) <: Quantity

    # param_info + show for every conductivity type
    for c in (ConstantConductivity(), T_Conductivity_Whittington(), T_Conductivity_Whittington_parameterised(), k_mantle)
        @test param_info(c) isa MaterialParamsInfo
        @test sprint(show, c) isa String
    end
    # ConstantConductivity array-fill callable + Integer-args compute + in-place
    cc = ConstantConductivity()
    @test size(cc(2, 3)) == (2, 3)
    @test compute_conductivity(cc, 2, 3) == cc(2, 3)
    karr2 = zeros(4)
    compute_conductivity!(karr2, cc, (;))
    @test all(karr2 .== NumValue(cc.k))

    TP_indirect = TP_Conductivity(;
        a = 1.72,
        b = 807.0e0,
        c = 350,
        d = 0.0,
    )
    @test isbits(TP_indirect)
    @test TP_indirect.a.val == 1.72
    @test TP_indirect.b.val == 807.0
    @test TP_indirect.c.val == 350
    @test TP_indirect.d.val == 0.0

    # Test with arrays
    T_array = T * ones(10)'
    Cp_array = similar(T_array)
    compute_heatcapacity!(Cp_array, Cp1, (;))
    @test Cp_array[1] ≈ 1050

    Cp_array = similar(T_array)
    compute_heatcapacity!(Cp_array, Cp2, (; T = T_array))
    @test sum(Cp_array[i, 1] for i in axes(Cp_array, 1)) ≈ 11667.035717418683

    T_array = T * ones(10)'
    Cp_array = zeros(size(T_array))
    compute_heatcapacity!(Cp_array, Cp2, (; T = T_array))
    @test sum(Cp_array[i, 1] for i in axes(Cp_array, 1)) ≈ 11667.035717418683

    # Check that it works if we give a phase array
    MatParam = Array{MaterialParams, 1}(undef, 3)
    MatParam[1] = SetMaterialParams(;
        Name = "Mantle", Phase = 1, HeatCapacity = ConstantHeatCapacity()
    )

    MatParam[2] = SetMaterialParams(;
        Name = "Crust", Phase = 2, HeatCapacity = T_HeatCapacity_Whittington()
    )

    MatParam[3] = SetMaterialParams(;
        Name = "Crust1", Phase = 3, HeatCapacity = Vector_HeatCapacity(Cp = fill(1500.0, 100))
    )

    Mat_tup = Tuple(MatParam)

    Mat_tup1 = (
        SetMaterialParams(; Name = "Mantle", Phase = 1, HeatCapacity = ConstantHeatCapacity()),
        SetMaterialParams(;
            Name = "Crust", Phase = 2, HeatCapacity = ConstantHeatCapacity(; Cp = 1100J / kg / K)
        ),
        SetMaterialParams(;
            Name = "Crust1", Phase = 3, HeatCapacity = ConstantHeatCapacity(; Cp = 1200J / kg / K)
        ),
    )

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    @views Phases[:, :, 20:end] .= 2
    @views Phases[:, :, 50:end] .= 3

    Cp = zeros(size(Phases))
    T = fill(1500.0e0, size(Phases))
    P = zeros(size(Phases))

    args = (; T = T, index = fill(10, size(T)))
    compute_heatcapacity!(Cp, Mat_tup, Phases, args)    # computation routine w/out P (not used in most heat capacity formulations)
    @test sum(Cp[1, 1, k] for k in axes(Cp, 3)) ≈ 134023.72170619245

    # check with array of constant properties (and no required input args)
    args1 = (;)
    compute_heatcapacity!(Cp, Mat_tup1, Phases, args1)    # computation routine w/out P (not used in most heat capacity formulations)
    @test sum(Cp[1, 1, k] for k in axes(Cp, 3)) ≈ 114150.0

    num_alloc = @allocated compute_heatcapacity!(Cp, Mat_tup, Phases, args)
    @test sum(Cp[1, 1, k] for k in axes(Cp, 3)) ≈ 134023.72170619245

    @test num_alloc == 0

    # test if we provide phase ratios
    PhaseRatio = zeros(n, n, n, 3)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end
    compute_heatcapacity!(Cp, Mat_tup, PhaseRatio, args)
    num_alloc = @allocated compute_heatcapacity!(Cp, Mat_tup, PhaseRatio, args)
    @test sum(Cp[1, 1, k] for k in axes(Cp, 3)) ≈ 134023.72170619245
    @test num_alloc == 0


    # Test latent heat based heat capacity
    CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 10km)
    x_D = Latent_HeatCapacity(Q_L = 500.0e3 * J / kg)
    x_D1 = Latent_HeatCapacity(Cp = ConstantHeatCapacity())
    x_ND = nondimensionalize(x_D, CharUnits_GEO)
    x_ND1 = nondimensionalize(x_D1, CharUnits_GEO)

    @test isbits(x_D)
    @test isbits(x_D1)
    @test isbits(x_ND)
    @test isdimensional(x_D) == true
    @test isdimensional(x_D1) == true
    @test isdimensional(x_ND) == false
    @test isdimensional(x_ND1) == false

    dϕdT = 0.1
    dϕdT_ND = nondimensionalize(dϕdT / K, CharUnits_GEO)
    args = (; dϕdT = dϕdT, T = 300.0 + 273)
    args_ND = (; dϕdT = dϕdT_ND, T = 300.0 + 273)
    @test compute_heatcapacity(x_D, args) == 1050 + 500.0e3 * dϕdT

    @test compute_heatcapacity(x_D1, args) == 1050 + 400.0e3 * dϕdT

    x_ND = nondimensionalize(x_D, CharUnits_GEO)
    Cp_nd = compute_heatcapacity(x_ND, args_ND)
    @test compute_heatcapacity(x_D, args) ≈ dimensionalize(Cp_nd, J / kg / K, CharUnits_GEO).val

    x_ND1 = nondimensionalize(x_D1, CharUnits_GEO)
    Cp_nd1 = compute_heatcapacity(x_ND1, args_ND)
    @test compute_heatcapacity(x_D1, args) ≈ dimensionalize(Cp_nd1, J / kg / K, CharUnits_GEO).val

    #Temperature-dependent latent heat based heat capacity

    T = 300.0 + 273
    dϕdT = 0.1
    args = (; T = T, dϕdT = dϕdT)

    x_D = Latent_HeatCapacity(Cp = T_HeatCapacity_Whittington())

    @test isbits(x_D)
    @test isdimensional(x_D) == true

    @test compute_heatcapacity(x_D, args) == 41052.29268922852
    @test FD.derivative(x -> compute_heatcapacity(x_D, (; T = x, dϕdT = dϕdT)), T) == 0.6260890173995907
    @test FD.derivative(x -> compute_heatcapacity(x_D, (; T = T, dϕdT = x)), dϕdT) == 400000.0

    dϕdT_ND = nondimensionalize(dϕdT / K, CharUnits_GEO)
    args_ND = (; T = ustrip.(T * K / CharUnits_GEO.Temperature), dϕdT = dϕdT_ND)
    x_ND = nondimensionalize(x_D, CharUnits_GEO)

    @test isdimensional(x_ND) == false
    @test isbits(x_ND)

    Cp_nd = compute_heatcapacity(x_ND, args_ND)
    @test compute_heatcapacity(x_D, args) ≈ dimensionalize(Cp_nd, J / kg / K, CharUnits_GEO).val

    Cp_PD = zeros(11, 11)
    Rhyolite = joinpath(@__DIR__, "test_data", "MAGEMin_Rhyolite.in")
    PD_MAGEMin = MAGEMin_Diagram(Rhyolite)
    args = (; T = 1200.0 + 273, P = 1.0e7, index = 10)
    compute_heatcapacity!(Cp_PD, PD_MAGEMin, args)
    @test Cp_PD[1, 1] ≈ 1420.1926074594287

    # -----------------------

    # Conductivity ----------

    # Constant

    # Constant conductivity
    cond = ConstantConductivity()
    @test isbits(cond)
    @test NumValue(cond.k) == 3.0
    @test cond.k.unit == u"W" / K / m
    @test GeoParams.get_k(cond) == 3.0

    cond = nondimensionalize(cond, CharUnits_GEO)
    @test NumValue(cond.k) ≈ 3.8194500000000007

    @test compute_conductivity(cond; T = 100.0) ≈ 3.8194500000000007 # compute

    # ConstantConductivity vararg constructor
    cond_vararg = ConstantConductivity(2.0Watt / m / K)
    @test NumValue(cond_vararg.k) == 2.0

    # Temperature-dependent conductivity
    # dimensional
    T = collect(250.0e0:100:1250.0e0)
    cond2 = T_Conductivity_Whittington()
    k = compute_conductivity(cond2, T)
    @test isbits(cond2)
    @test sum(k) ≈ 27.2064825361914

    # nondimensional
    cond2_nd = T_Conductivity_Whittington()
    cond2_nd = nondimensionalize(cond2_nd, CharUnits_GEO)
    T_nd = Float64.(ustrip.(T / CharUnits_GEO.Temperature))
    k_nd = compute_conductivity(cond2_nd, T_nd)
    @test sum(k_nd) ≈ 34.63793324095208

    k1 = zeros(size(T))
    args = (; T = ustrip.(T))
    compute_conductivity!(k1, cond2, args)
    @test sum(abs.(k - k1)) < 1.0e-13

    # Dimensionalize again and double-check the results
    @test sum(abs.(ustrip.(k_nd * CharUnits_GEO.conductivity) - k)) < 1.0e-11

    # Scalar form (keyword T) hits a different code path than the array form
    cond_w = T_Conductivity_Whittington()
    @testset "T_Conductivity_Whittington scalar" begin
        k_below = compute_conductivity(cond_w; T = 500.0)   # T < Tcutoff (846 K)
        k_above = compute_conductivity(cond_w; T = 1100.0)  # T > Tcutoff
        @test k_below ≈ compute_conductivity(cond_w, [500.0])[1]
        @test k_above ≈ compute_conductivity(cond_w, [1100.0])[1]
        @test k_below > k_above  # conductivity decreases at high T for this model
    end

    # Temperature-dependent parameterised conductivity
    # dimensional
    T = collect(250.0e0:100:1250.0e0)
    cond2 = T_Conductivity_Whittington_parameterised()
    k = compute_conductivity(cond2, T)
    @test isbits(cond2)
    @test sum(k) ≈ 27.553653387829254

    # nondimensional
    cond2_nd = T_Conductivity_Whittington_parameterised()
    cond2_nd = nondimensionalize(cond2_nd, CharUnits_GEO)
    T_nd = Float64.(ustrip.(T / CharUnits_GEO.Temperature))
    k_nd = compute_conductivity(cond2_nd, T_nd)
    @test sum(k_nd) ≈ 35.079933810714806

    # Dimensionalize again and double-check the results
    @test sum(abs.(ustrip.(k_nd * CharUnits_GEO.conductivity) - k)) < 1.0e-11

    # Scalar form via named-tuple args (hits the functor code path)
    cond_p = T_Conductivity_Whittington_parameterised()
    @test compute_conductivity(cond_p, (; T = 500.0)) ≈ compute_conductivity(cond_p, [500.0])[1]

    # TP_Conductivity string constructor (different from keyword constructor)
    k_tp_str = TP_Conductivity("LowerCrust", 1.18Watt / K / m, 474Watt / m, 77K, 0 / MPa)
    @test k_tp_str isa TP_Conductivity
    @test k_tp_str.Name == Tuple("LowerCrust")

    # Scalar TP_Conductivity via named-tuple args: d==0 branch and d!=0 branch
    k_tp = Set_TP_Conductivity("Mantle")
    @test compute_conductivity(k_tp, (; P = 0.0, T = 800.0)) ≈ compute_conductivity(k_tp, [0.0], [800.0])[1]
    k_tp_pdep = TP_Conductivity(; Name = "Custom", a = 1.0Watt / K / m, b = 100Watt / m, c = 50K, d = 1.0e-5 / MPa)
    @test compute_conductivity(k_tp_pdep, (; P = 1.0, T = 500.0)) > compute_conductivity(k_tp_pdep, (; P = 0.0, T = 500.0))

    # Check if we use arrays
    T_array = ustrip.(T) * ones(100)'
    k_array = copy(T_array)
    P_array = copy(T_array)

    args = (T = T_array, P = P_array)
    compute_conductivity!(k_array, cond, args)
    @test k_array[1] ≈ 3.8194500000000007

    compute_conductivity!(k_array, cond2, (; T = T_array))
    @test sum(k_array) ≈ 2755.3653387829254

    k_TP = Set_TP_Conductivity("LowerCrust")
    compute_conductivity!(k_array, k_TP, (P = P_array, T = T_array))
    @test sum(k_array) ≈ 2055.7129327367625

    # Check that it works if we give a phase array
    MatParam = Array{MaterialParams, 1}(undef, 3)
    MatParam[1] = SetMaterialParams(;
        Name = "Mantle", Phase = 1, Conductivity = ConstantConductivity()
    )

    MatParam[2] = SetMaterialParams(;
        Name = "Crust", Phase = 2, Conductivity = T_Conductivity_Whittington()
    )

    MatParam[3] = SetMaterialParams(;
        Name = "MantleLithosphere", Phase = 3, Conductivity = Set_TP_Conductivity("Mantle")
    )

    Mat_tup = Tuple(MatParam)

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    @views Phases[:, :, 20:end] .= 2
    @views Phases[:, :, 60:end] .= 3

    PhaseRatio = zeros(n, n, n, 3)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end

    k = zeros(size(Phases))
    T = fill(1500.0e0, size(Phases))
    P = zeros(size(Phases))
    args = (P = P, T = T)

    compute_conductivity!(k, Mat_tup, Phases, args)
    @test sum(k) ≈ 1.9216938849389635e6
    num_alloc = @allocated compute_conductivity!(k, Mat_tup, Phases, args)
    @test num_alloc == 0

    compute_conductivity!(k, Mat_tup, PhaseRatio, args)
    @test sum(k) ≈ 1.9216938849389635e6
    num_alloc = @allocated compute_conductivity!(k, Mat_tup, PhaseRatio, args)
    @test num_alloc == 0

    ######

    # TP-dependent conductivity for different predefines cases
    T = Vector{Float64}(250:100:1250)
    P = 1.0e6 * ones(size(T)) / ustrip(uconvert(Pa, 1MPa))  # must be in MPa!
    List = "LowerCrust", "Mantle", "OceanicCrust", "UpperCrust"
    Sol_kT = 20.55712932736763, 28.700405819019323, 20.55712932736763, 19.940302462417037
    for i in eachindex(List)
        k_TP = Set_TP_Conductivity(List[i])
        k = compute_conductivity(k_TP, P, T)         # note that P must be in MPa
        @test sum(k) ≈ Sol_kT[i]

        k_TP_nd = deepcopy(k_TP)
        k_TP_nd = nondimensionalize(k_TP_nd, CharUnits_GEO)
        T_nd = Float64.(ustrip.(T / CharUnits_GEO.Temperature))
        P_nd = Float64.(ustrip(P / CharUnits_GEO.stress))
        k_nd = compute_conductivity(k_TP_nd, P_nd, T_nd)

        @test ustrip(sum(abs.(ustrip.(k_nd * CharUnits_GEO.conductivity) - k))) < 1.0e-11
    end

    T = [200.0 300.0; 400.0 500.0]
    k1 = compute_conductivity(cond2, T)
    @test FD.derivative(x -> compute_conductivity(cond2, (; T = x)), T[1]) == -0.007109905535
    # -----------------------

    # Latent heat -----------
    a = ConstantLatentHeat(Q_L = 400.0e3J / kg)
    Q_L = compute_latent_heat(a)
    @test isbits(a)
    @test Q_L == 400.0e3
    @test param_info(a) isa MaterialParamsInfo
    @test occursin("latent heat", sprint(show, a))
    @test compute_latent_heat(a, (;)) == 400.0e3      # `s(args)` form

    # Array-fill callable form: a(m, n) -> fill(Q_L, m, n)
    arr_ql = a(3, 4)
    @test size(arr_ql) == (3, 4)
    @test all(==(400.0e3), arr_ql)

    a = nondimensionalize(a, CharUnits_GEO)
    Q_L = compute_latent_heat(a)
    @test Q_L ≈ 4.0e21

    # Check that it works if we give a phase array (including with an empty field)
    Mat_tup = (
        SetMaterialParams(; Name = "Mantle", Phase = 1, LatentHeat = ConstantLatentHeat(Q_L = 400.0e3J / kg)),
        SetMaterialParams(;
            Name = "Crust", Phase = 2, LatentHeat = ConstantLatentHeat(; Q_L = 153.0e3J / kg)
        ),
        SetMaterialParams(; Name = "MantleLithosphere", Phase = 3),
    )

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    @views Phases[:, :, 20:end] .= 2
    @views Phases[:, :, 60:end] .= 3

    PhaseRatio = zeros(n, n, n, 3)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end

    Hl = zeros(size(Phases))
    z = fill(10.0e3, size(Phases))
    args = (;)

    compute_latent_heat!(Hl, Mat_tup, Phases, args)
    @test minimum(Hl) ≈ 0.0
    @test maximum(Hl) ≈ 400.0e3
    @test Hl[50, 50, 50] ≈ 153.0e3

    compute_latent_heat!(Hl, Mat_tup, PhaseRatio, args)
    @test sum(Hl) ≈ 1.372e11

    # -----------------------

    # Radioactive heat ------
    a = ConstantRadioactiveHeat()
    H_r = compute_radioactive_heat(a)
    @test isbits(a)
    @test H_r ≈ 1.0e-6

    # Array-fill callable form
    arr_hr = a(2, 5)
    @test size(arr_hr) == (2, 5)
    @test all(≈(1.0e-6), arr_hr)

    a = nondimensionalize(a, CharUnits_GEO)
    H_r = compute_radioactive_heat(a)
    @test H_r ≈ 0.1

    # Vararg constructors
    @test ConstantRadioactiveHeat(1.0e-6Watt / m^3).H_r.val ≈ 1.0e-6

    # depth-dependent radioactive heating:
    a = ExpDepthDependentRadioactiveHeat()
    z = 10.0e3
    H_r = compute_radioactive_heat(a, (z = z))
    @test isbits(a)
    @test H_r ≈ 3.678794411714423e-7

    # Typed scalar functor — z must be same type as struct parameter _T
    @test compute_radioactive_heat(a; z = Float64(10.0e3)) ≈ 3.678794411714423e-7

    # ExpDepthDependentRadioactiveHeat vararg constructor
    a_vararg = ExpDepthDependentRadioactiveHeat(1.0e-6Watt / m^3, 10.0e3m, 0.0m)
    @test a_vararg.H_0.val ≈ 1.0e-6

    Nx, Nz = 101, 101
    z = ones(Nx, Nz) * 10.0e3
    Hr = zero(z)
    compute_radioactive_heat!(Hr, a, (; z = z))

    @test sum(H_r) ≈ 3.678794411714423e-7

    # array functor + array compute_radioactive_heat (not just the in-place form)
    z_arr = fill(10.0e3, 5)
    @test all(a(z_arr) .≈ 3.678794411714423e-7)
    @test all(compute_radioactive_heat(a, z_arr) .≈ 3.678794411714423e-7)
    # show + param_info for both radioactive-heat types
    @test occursin("radioactive heat", sprint(show, ConstantRadioactiveHeat()))
    @test sprint(show, a) isa String
    @test param_info(ConstantRadioactiveHeat()) isa MaterialParamsInfo
    @test param_info(a) isa MaterialParamsInfo

    # Struct-based dispatch (AbstractMaterialParamsStruct path)
    mp_heat = SetMaterialParams(; Name = "test_heat", Phase = 1, RadioactiveHeat = ConstantRadioactiveHeat())
    @test compute_radioactive_heat(mp_heat, (;)) ≈ 1.0e-6
    mp_no_heat = SetMaterialParams(; Name = "test_no_heat", Phase = 2)
    @test compute_radioactive_heat(mp_no_heat, (;)) == 0.0

    # in-place on an array via the vararg dispatcher
    H_r_arr = zeros(3, 3)
    compute_radioactive_heat!(H_r_arr, ConstantRadioactiveHeat(), (;))
    @test all(H_r_arr .≈ 1.0e-6)

    # Check that it works if we give a phase array (including with an empty field)
    Mat_tup = (
        SetMaterialParams(;
            Name = "Mantle", Phase = 1, RadioactiveHeat = ConstantRadioactiveHeat()
        ),
        SetMaterialParams(;
            Name = "Crust", Phase = 2, RadioactiveHeat = ExpDepthDependentRadioactiveHeat()
        ),
        SetMaterialParams(; Name = "MantleLithosphere", Phase = 3),
    )
    Mat_tup1 = (
        SetMaterialParams(;
            Name = "Mantle", Phase = 1, RadioactiveHeat = ConstantRadioactiveHeat()
        ),
        SetMaterialParams(;
            Name = "Crust", Phase = 2, RadioactiveHeat = ConstantRadioactiveHeat()
        ),
        SetMaterialParams(; Name = "MantleLithosphere", Phase = 3),
    )

    # test computing material properties
    n = 100
    Phases = ones(Int64, n, n, n)
    @views Phases[:, :, 20:end] .= 2
    @views Phases[:, :, 60:end] .= 3

    PhaseRatio = zeros(n, n, n, 3)
    for i in CartesianIndices(Phases)
        j = Phases[i]
        I = CartesianIndex(i, j)
        PhaseRatio[I] = 1.0
    end

    Hr = zeros(size(Phases))
    z = fill(10.0e3, size(Phases))
    args = (z = z,)

    compute_radioactive_heat!(Hr, Mat_tup, Phases, args)
    @test minimum(Hr) ≈ 0.0
    @test maximum(Hr) ≈ 1.0e-6
    @test Hr[50, 50, 50] ≈ 3.678794411714423e-7

    args1 = (;)
    compute_radioactive_heat!(Hr, Mat_tup1, Phases, args1)
    @test Hr[50, 50, 50] ≈ 1.0e-6

    num_alloc = @allocated compute_radioactive_heat!(Hr, Mat_tup, Phases, args)
    @test num_alloc == 0

    compute_radioactive_heat!(Hr, Mat_tup, PhaseRatio, args)
    @test sum(Hr) ≈ 0.33715177646857664

    # -----------------------

    # Shear heating -------
    Χ = ConstantShearheating(1.0)
    @test isbits(Χ)

    # Define parameters as vectors
    τ = (1, 2, 2, 3) .* 1.0e6
    ε = (1.0, 0.1, 0.1, 1.0)
    ε_el = (0.01, 0.01, 0.01, 0.01)

    τ_2D = [1 2; 2 3] * 1.0e6
    ε_2D = [1 0.1; 0.1 1]
    ε_el_2D = [0.01 0.01; 0.01 0.01]

    # With elasticity
    H_s1 = compute_shearheating(Χ, τ, ε, ε_el)
    H_s2 = compute_shearheating(Χ, τ_2D, ε_2D, ε_el_2D)
    @test H_s1 ≈ 4.32e6
    @test H_s2 ≈ 4.32e6

    # No elasticity
    H_s3 = compute_shearheating(Χ, τ, ε)
    H_s4 = compute_shearheating(Χ, τ_2D, ε_2D)
    @test H_s3 ≈ 4.4e6
    @test H_s4 ≈ 4.4e6

    # symmetric tensors
    τ = (1, 3, 2) .* 1.0e6
    ε = (1.0, 1.0, 0.1)
    ε_el = (0.01, 0.01, 0.01)
    @test H_s1 == compute_shearheating(Χ, τ, ε, ε_el)
    @test H_s3 == compute_shearheating(Χ, τ, ε)

    # test in-place computation
    n = 12
    τ_xx = fill(1.0e6, n, n)
    τ_xy = fill(2.0e6, n, n)
    τ_yx = fill(3.0e6, n, n)
    τ_yy = fill(4.0e6, n, n)
    ε_xx = fill(1.0, n, n)
    ε_xy = fill(0.1, n, n)
    ε_yx = fill(0.1, n, n)
    ε_yy = fill(1.0, n, n)
    ε_el_xx = fill(0.01, n, n)
    ε_el_xy = fill(0.01, n, n)
    ε_el_yx = fill(0.01, n, n)
    ε_el_yy = fill(0.01, n, n)
    H_s = similar(τ_xx)
    τ = τ_xx, τ_xy, τ_yy, τ_yx
    ε = ε_xx, ε_xy, ε_yy, ε_yx
    ε_el = ε_el_xx, ε_el_xy, ε_el_yy, ε_el_yx
    compute_shearheating!(H_s, Χ, τ, ε, ε_el)
    @test all(x == 5.4e6 for x in H_s)

    compute_shearheating!(H_s, Χ, τ, ε)
    @test all(x == 5.5e6 for x in H_s)

    # Now in non-dimensional units
    τ = [1 2 3 4]
    ε = [1 0.1 0.1 1]
    ε_el = [0.01 0.01 0.01 0.01]

    τ_2D = [1 2; 3 4]
    ε_2D = [1 0.1; 0.1 1]
    ε_el_2D = [0.01 0.01; 0.01 0.01]
    Χ = nondimensionalize(Χ, CharUnits_GEO)
    info = param_info(Χ)

    H_s1 = compute_shearheating(Χ, τ, ε, ε_el)
    H_s2 = compute_shearheating(Χ, τ_2D, ε_2D, ε_el_2D)
    H_s3 = compute_shearheating(Χ, τ, ε)
    H_s4 = compute_shearheating(Χ, τ_2D, ε_2D)
    @test H_s1 ≈ H_s2 ≈ 5.4
    @test H_s3 ≈ H_s4 ≈ 5.5

    # test material structs
    rheology = (
        SetMaterialParams(;
            Name = "Mantle", Phase = 1, ShearHeat = ConstantShearheating(Χ = 0.0NoUnits),
        ),
        SetMaterialParams(;
            Name = "Crust", Phase = 2, ShearHeat = ConstantShearheating(Χ = 1.0NoUnits),
        ),
    )
    # τ and ε are required: without them the call would dispatch back to itself
    @test_throws MethodError compute_shearheating(ConstantShearheating(), (;))

    @test iszero(compute_shearheating(rheology[1], τ, ε, ε_el))
    @test compute_shearheating(rheology[2], τ, ε, ε_el) == 5.4
    @test iszero(compute_shearheating(rheology, 1, τ, ε, ε_el))
    @test compute_shearheating(rheology, 2, τ, ε, ε_el) == 5.4

    # material with no ShearHeat field set -> early `return 0.0` branch
    mat_no_sh = SetMaterialParams(; Name = "NoSH", Phase = 1, Density = ConstantDensity())
    @test compute_shearheating(mat_no_sh, τ, ε, ε_el) == 0.0

    # Test with phase ratios
    phase = SA[0.5, 0.5] # static array
    @test compute_shearheating(rheology, phase, τ, ε, ε_el) == 2.7
    phase = (0.5, 0.5) # tuple
    @test compute_shearheating(rheology, phase, τ, ε, ε_el) == 2.7

    # 3D shear heating tests
    τ_3D = [
        1.0e0 2.0e0 3.0e0
        2.0e0 5.0e0 6.0e0
        3.0e0 6.0e0 9.0e0
    ]
    ε_3D = [
        1.0e0  1.0e-1 1.0e-1
        1.0e-1 1.0e0  1.0e-1
        1.0e-1 1.0e-1 1.0e0
    ]
    ε_el_3D = fill(0.01, 3, 3)

    τ_3D_voigt = 1.0e0, 5.0e0, 9.0e0, 6.0e0, 3.0e0, 2.0e0
    ε_3D_voigt = 1.0e0, 1.0e0, 1.0e0, 0.1, 0.1, 0.1
    ε_el_3D_voigt = ntuple(_ -> 1.0e-2, Val(6))

    H_s5 = compute_shearheating(Χ, τ_3D, ε_3D, ε_el_3D)
    H_s6 = compute_shearheating(Χ, τ_3D_voigt, ε_3D_voigt, ε_el_3D_voigt)
    H_s7 = compute_shearheating(Χ, τ_3D, ε_3D)
    H_s8 = compute_shearheating(Χ, τ_3D_voigt, ε_3D_voigt)
    @test H_s5 ≈ H_s6 ≈ 16.83
    @test H_s7 ≈ H_s7 ≈ 17.2

    phase = SA[0.5, 0.5] # static array
    H_s9 = compute_shearheating(rheology, phase, τ_3D, ε_3D, ε_el_3D)
    H_s10 = compute_shearheating(rheology, 1, τ_3D, ε_3D, ε_el_3D)
    H_s11 = compute_shearheating(rheology[1], τ_3D, ε_3D, ε_el_3D)
    H_s12 = compute_shearheating(rheology, phase, τ_3D_voigt, ε_3D_voigt, ε_el_3D_voigt)
    H_s13 = compute_shearheating(rheology, 1, τ_3D_voigt, ε_3D_voigt, ε_el_3D_voigt)
    H_s14 = compute_shearheating(rheology[1], τ_3D_voigt, ε_3D_voigt, ε_el_3D_voigt)
    @test H_s9 ≈ H_s12 ≈ 8.415
    @test all(iszero, (H_s10, H_s11, H_s13, H_s14))
end

@testset "Conductivity dispatch branches" begin
    Tarr = collect(300.0:100.0:900.0)
    k = zeros(length(Tarr))
    # temperature-dependent conductivity over an array — regression values at T=300 K
    compute_conductivity!(k, T_Conductivity_Whittington(), (; T = Tarr))
    @test k[1] ≈ 3.7776379430065825 rtol = 1.0e-9
    @test k[end] ≈ 1.9204488975556968 rtol = 1.0e-9
    compute_conductivity!(k, T_Conductivity_Whittington_parameterised(), (; T = Tarr))
    @test k[1] ≈ 3.83781682146175 rtol = 1.0e-9
    # T/P-dependent conductivity: param_info + show (d == 0 branch)
    tp = TP_Conductivity()
    @test occursin("a_k", string(param_info(tp).Equation))
    @test occursin("T/P dependent conductivity", sprint(show, tp))
    # vararg compute_conductivity entry point
    @test compute_conductivity(ConstantConductivity(); T = 500.0) == 3.0
end

@testset "compute_enthalpy" begin
    PD = MAGEMin_Diagram(joinpath(@__DIR__, "test_data", "MAGEMin_Rhyolite.in"))
    whittington = T_HeatCapacity_Whittington()
    latent = Latent_HeatCapacity(T_HeatCapacity_Whittington(), 400.0e3J / kg)
    args = (; P = 2.0e7, index = 3)
    h(s, T) = compute_enthalpy(s, (; args..., T))
    Cp(s, T) = compute_heatcapacity(s, (; args..., T))

    # analytic laws: dh/dT = Cp on both sides of a branch point, and h is continuous across it
    for (name, s, Ts, Tb) in (
            ("constant", ConstantHeatCapacity(), (300.0, 900.0), nothing),
            ("vector", Vector_HeatCapacity(Cp = [1000.0, 1100.0, 1200.0]), (300.0, 900.0), nothing),
            ("Whittington", whittington, (700.0, 1100.0), 846.0),
            ("Moitra", T_HeatCapacity_Moitra(), (800.0, 1200.0), 1000.0),
            ("latent wraps its sensible law", latent, (700.0, 1100.0), 846.0),
        )
        @testset "$name" begin
            for T in Ts
                @test FD.derivative(T -> h(s, T), T) ≈ Cp(s, T)
            end
            if !isnothing(Tb)
                @test h(s, prevfloat(Tb)) ≈ h(s, nextfloat(Tb)) rtol = 1.0e-12
            end
            @test (@inferred compute_enthalpy(s, (; args..., T = 900.0))) isa Float64
        end
    end
    @test h(latent, 1000.0) - h(latent, 700.0) == h(whittington, 1000.0) - h(whittington, 700.0)

    # phase diagram: h at the table nodes is the trapezoid sum of the tabulated Cp, and it
    # continues linearly with the boundary Cp outside the table (773.15–1473.15 K)
    T0, dT, nT = PD.SpecificCp.T0, PD.SpecificCp.dT, PD.SpecificCp.numT
    P = PD.SpecificCp.P0 + 3 * PD.SpecificCp.dP
    Cp_nodes = [compute_heatcapacity(PD, (; T = T0 + (i - 1) * dT, P)) for i in 1:nT]
    h_nodes = [compute_enthalpy(PD, (; T = T0 + (i - 1) * dT, P)) for i in 1:nT]
    @test h_nodes[1] == 0
    @test diff(h_nodes) ≈ dT .* (Cp_nodes[1:(end - 1)] .+ Cp_nodes[2:end]) ./ 2
    # between nodes, h is linear in T
    @test compute_enthalpy(PD, (; T = T0 + 4.25dT, P)) ≈ 0.75h_nodes[5] + 0.25h_nodes[6]
    @test compute_enthalpy(PD, (; T = T0 - 100, P)) ≈ -100Cp_nodes[1]
    @test compute_enthalpy(PD, (; T = T0 + (nT - 1) * dT + 50, P)) ≈ h_nodes[end] + 50Cp_nodes[end]
    @test FD.derivative(T -> compute_enthalpy(PD, (; T, P)), T0 + (nT - 1) * dT + 50) ≈ Cp_nodes[end]

    # a Perple_X file without an Enthalpy column gets one built from SpecificCp; an Enthalpy column is used as is
    mktempdir() do dir
        function perplex_diagram(columns, rows)
            file = joinpath(dir, "diagram.in")
            # 48 comment lines, the column names, then T0, dT, numT, P0, dP, numP
            header = [fill("comment", 48); columns; "300.0"; "100.0"; "3"; "1.0e5"; "1.0e5"; "2"]
            write(file, join([header; rows], '\n'))
            return PerpleX_LaMEM_Diagram(file)
        end
        grid = [(T, P) for P in (1.0e5, 2.0e5) for T in (300.0, 400.0, 500.0)]
        columns = "[SpecificCp, cp, J/kg/K] [Temperature, T, K] [Pressure, P, Pa]"
        rows = ["$(800 + T) $T $P" for (T, P) in grid]

        built = perplex_diagram(columns, rows)
        @test [compute_enthalpy(built, (; T, P = 1.0e5)) for T in (300.0, 400.0, 500.0)] ≈ [0.0, 115000.0, 240000.0]

        read = perplex_diagram("[Enthalpy, h, J/kg] " * columns, ["$(2000T) $row" for ((T, P), row) in zip(grid, rows)])
        @test compute_enthalpy(read, (; T = 450.0, P = 1.5e5)) ≈ 2000 * 450.0
        @test compute_enthalpy(read, (; T = 600.0, P = 1.5e5)) ≈ 2000 * 500.0 + 1300 * 100
    end

    # MaterialParams, phase index and phase ratios
    rheology = (
        SetMaterialParams(; Phase = 1, HeatCapacity = ConstantHeatCapacity()),
        SetMaterialParams(; Phase = 2, HeatCapacity = whittington),
        SetMaterialParams(; Phase = 3, HeatCapacity = PD),
    )
    a = (; T = 900.0, P = 2.0e7)
    @test compute_enthalpy(rheology[2], a) == compute_enthalpy(whittington, a)
    @test compute_enthalpy(rheology, 2, a) == compute_enthalpy(whittington, a)
    @test compute_enthalpy(rheology, 3, a) == compute_enthalpy(PD, a)
    @test compute_enthalpy(rheology, SA[0.25, 0.75, 0.0], a) ≈
        0.25 * compute_enthalpy(rheology[1], a) + 0.75 * compute_enthalpy(whittington, a)
    @test_throws MethodError compute_enthalpy(T_HeatCapacity_Moitra_smoothed(), a)
    @test_throws MethodError compute_enthalpy(ThreePhase_HeatCapacity(), a)

    # units, precision, isbits and allocations
    @test ustrip(J / kg, compute_enthalpy(whittington, (; T = 900.0K)) - compute_enthalpy(whittington, (; T = 700.0K))) ≈
        compute_enthalpy(whittington, (; T = 900.0)) - compute_enthalpy(whittington, (; T = 700.0))
    @test compute_enthalpy(whittington, (; T = 900.0f0)) isa Float32
    @test compute_enthalpy(convert_precision(Float32, PD), (; T = 900.0f0, P = 2.0f7)) isa Float32
    @test isbits(whittington) && isbits(latent) && isbits(T_HeatCapacity_Moitra())
    # a function barrier, so that the boxed return value of a dynamic call does not count
    allocations(s::S, xs::X) where {S, X} = @allocated compute_enthalpy(s, xs...)
    for (s, x) in ((whittington, a), (latent, a), (PD, a), (PD, (; T = 2000.0, P = 2.0e7)), (rheology, 2), (rheology, SA[0.25, 0.75, 0.0]))
        xs = s isa Tuple ? (x, a) : (x,)
        allocations(s, xs)
        @test allocations(s, xs) == 0
    end
end

@testset "energy laws: documented domains" begin
    # constructors reject parameters outside the documented or meaningful range
    for Χ in (-0.1, 1.1, NaN)
        @test_throws "0 ≤ Χ ≤ 1" ConstantShearheating(Χ)
        @test_throws "0 ≤ Χ ≤ 1" ConstantShearheating(; Χ = Χ * NoUnits)
    end
    @test ConstantShearheating(1).Χ.val == 1.0
    for x in (0.0, -1.0, NaN, Inf)
        @test_throws "h_r > 0" ExpDepthDependentRadioactiveHeat(; h_r = x * m)
        @test_throws "molmass > 0" T_HeatCapacity_Whittington(; molmass = x * kg / mol)
        @test_throws "ΔTg > 0" T_HeatCapacity_Moitra_smoothed(; ΔTg = x * K)
    end
    # each constructor still accepts plain numbers and fields
    for law in (T_HeatCapacity_Whittington(), T_HeatCapacity_Moitra_smoothed(), ExpDepthDependentRadioactiveHeat(), ConstantShearheating(0.5))
        fields = ntuple(i -> getfield(law, i), fieldcount(typeof(law)))
        rebuilt = typeof(law).name.wrapper(fields...)
        @test rebuilt === law
        CD = GEO_units()
        @test all(NumValue(getfield(dimensionalize(nondimensionalize(law, CD), CD), i)) ≈ NumValue(fields[i]) for i in eachindex(fields))
    end
end

@testset "latent heat with units" begin
    for Cp in (ConstantHeatCapacity(), T_HeatCapacity_Whittington())
        law = Latent_HeatCapacity(; Cp)
        plain = compute_heatcapacity(law, (; T = 900.0, dϕdT = 1.0e-3))
        @test ustrip(J / kg / K, compute_heatcapacity(law, (; T = 900.0K, dϕdT = 1.0e-3 / K))) ≈ plain
        @test ustrip(J / kg / K, compute_heatcapacity(law, (; T = 900.0K))) ≈ compute_heatcapacity(law, (; T = 900.0))
        @test compute_heatcapacity(law, (; T = 900.0)) == compute_heatcapacity(Cp, (; T = 900.0))
        @test (@inferred compute_heatcapacity(law, (; T = 900.0f0, dϕdT = 1.0f-3))) isa Float32
        @test (@inferred compute_heatcapacity(law, (; T = 900.0f0))) isa Float32
    end
end

@testset "three-phase heat capacity without melt" begin
    law = ThreePhase_HeatCapacity()
    args = (; T = 1100.0, P = 1.0e6)
    ρg = compute_density(law.ρ.ρgas, args)
    cpx = compute_heatcapacity(law.Cpsolid, args)
    for i in 0:100
        ϕ_gas, ϕ_x = i / 100, (100 - i) / 100   # 1 - 0.9 - 0.1 is below zero in floating point
        @test compute_heatcapacity(law, (; args..., ϕ_gas, ϕ_x)) ≈
            (ϕ_x * 2600 * cpx + ϕ_gas * ρg * 3880) / (ϕ_x * 2600 + ϕ_gas * ρg)
    end
    @test isnan(compute_heatcapacity(law, (; args..., ϕ_gas = 0.2, ϕ_x = 0.9)))
end

@testset "enthalpy of a law without a low-temperature branch" begin
    for law in (T_HeatCapacity_Moitra(; Tg = 0.0K), T_HeatCapacity_Whittington(; Tcutoff = 0.0K))
        h(T) = compute_enthalpy(law, (; T))
        @test isfinite(h(900.0))
        @test FD.derivative(h, 900.0) ≈ compute_heatcapacity(law, (; T = 900.0))
        @test ustrip(J / kg, compute_enthalpy(law, (; T = 900.0K))) ≈ h(900.0)
        @test (@inferred compute_enthalpy(law, (; T = 900.0f0))) isa Float32
    end
end

@testset "radioactive heat call forms" begin
    law = ExpDepthDependentRadioactiveHeat()
    H = 1.0e-6 * exp(-1)
    @test ustrip(Watt / m^3, compute_radioactive_heat(law, (; z = 1.0e4m))) ≈ H
    @test ustrip(Watt / m^3, compute_radioactive_heat(law, (; z = 10.0km))) ≈ H
    @test compute_radioactive_heat(law; z = 1.0e4, T = 900.0) ≈ H
    @test compute_radioactive_heat(law, [0, 10000]) ≈ [1.0e-6, H]
    @test compute_radioactive_heat(law, [0.0f0, 1.0f4]) isa Vector{Float32}
    @test law([0.0, 1.0e4], (; T = 900.0)) ≈ [1.0e-6, H]
end

@testset "shear heating: Voigt tuples and component counts" begin
    law = ConstantShearheating(1.0)
    # full contractions of τ and of ε - ε_el, where each shear component counts twice
    τ2, ε2, e2 = (1.0, 2.0, 3.0), (0.5, 1.0, 1.5), (0.1, 0.2, 0.3)
    τ3, ε3, e3 = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0), (0.5, 1.0, 1.5, 2.0, 2.5, 3.0), (0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
    twice(τ, ε, w) = sum(w .* τ .* ε)
    allocations(l::L, xs::X) where {L, X} = @allocated compute_shearheating(l, xs...)
    for (τ, ε, e, w) in ((τ2, ε2, e2, (1, 1, 2)), (τ3, ε3, e3, (1, 1, 1, 2, 2, 2)))
        # entries of different types, in any of the arguments
        mixed(x) = (Float32(x[1]), Base.tail(x)...)
        whole = (Int.(τ)[1], Base.tail(τ)...)
        for t in (τ, mixed(τ), whole), r in (ε, mixed(ε))
            @test (@inferred compute_shearheating(law, t, r)) ≈ twice(τ, ε, w)
            for el in (e, mixed(e))
                @test (@inferred compute_shearheating(law, t, r, el)) ≈ twice(τ, ε .- e, w) rtol = 1.0e-6
                allocations(law, (t, r, el))
                @test allocations(law, (t, r, el)) == 0
            end
        end
        # derivatives with respect to one stress or strain-rate component
        n = length(τ)
        for i in 1:n
            at(x, v) = ntuple(j -> j == i ? v : x[j], n)
            @test FD.derivative(v -> compute_shearheating(law, at(τ, v), ε), τ[i]) ≈ w[i] * ε[i]
            @test FD.derivative(v -> compute_shearheating(law, τ, at(ε, v), e), ε[i]) ≈ w[i] * τ[i]
        end
        # arrays with different element types
        fields(x) = ntuple(j -> fill(j == 1 ? Float32(x[j]) : x[j], 4), n)
        H_s = zeros(4)
        compute_shearheating!(H_s, law, fields(τ), fields(ε))
        @test all(≈(twice(τ, ε, w)), H_s)
        compute_shearheating!(H_s, law, fields(τ), fields(ε), fields(e))
        @test all(≈(twice(τ, ε .- e, w); rtol = 1.0e-6), H_s)
        inplace(H, l, t, r, el) = @allocated compute_shearheating!(H, l, t, r, el)
        inplace(H_s, law, fields(τ), fields(ε), fields(e))
        @test inplace(H_s, law, fields(τ), fields(ε), fields(e)) == 0
    end
    @test FD.derivative(x -> compute_shearheating(law, (1.0, 2.0, x), (1.0, 1.0, 1.0)), 3.0) == 2

    # any container other than a tuple holds all components
    @test compute_shearheating(law, SA[1.0, 2.0, 3.0], SA[1.0, 1.0, 1.0]) == 6
    # tuples of all components may also have entries of different types
    @test (@inferred compute_shearheating(law, (1.0f0, 2.0, 2.0, 3.0), (1, 1.0, 1.0, 1.0))) == 8

    # every argument has the same number of components
    three, four = (1.0, 2.0, 3.0), (1.0, 1.0, 1.0, 1.0)
    message = "same number of components"
    for convert in (identity, SVector, collect)
        a, b = convert(three), convert(four)
        @test_throws message compute_shearheating(law, a, b)
        @test_throws message compute_shearheating(law, b, a)
        @test_throws message compute_shearheating(law, a, b, b)
        @test_throws message compute_shearheating(law, b, b, a)
        @test_throws DimensionMismatch compute_shearheating(law, a, b)
    end
    @test_throws message compute_shearheating(law, (1.0,), four)
    allocations(law, (SVector(four), SVector(four)))
    @test allocations(law, (SVector(four), SVector(four))) == 0
end

@testset "heat capacity: dual numbers at a branch point or bound" begin
    # `Dual(x, 1) <= x` is false, so the laws compare plain values
    whittington, moitra = T_HeatCapacity_Whittington(), T_HeatCapacity_Moitra()
    Cp(law, T) = compute_heatcapacity(law, (; T))
    for (law, T) in ((whittington, 846.0), (moitra, 1000.0)), slope in (1.0, -1.0)
        T_dual = FD.Dual(T, slope)
        @test FD.value(Cp(law, T_dual)) == Cp(law, T)
        Cp_array = [zero(T_dual)]
        compute_heatcapacity!(Cp_array, law, (; T = [T_dual]))
        @test FD.value(only(Cp_array)) == Cp(law, T)
        @test FD.value(compute_enthalpy(law, (; T = T_dual))) == compute_enthalpy(law, (; T))
    end

    # the enthalpy at a branch point belongs to the lower branch, whichever the sign of the partial
    for (law, T, Cp_low) in ((whittington, 846.0, Cp(whittington, 846.0)), (moitra, 1000.0, Cp(moitra, prevfloat(1000.0))))
        h(T) = compute_enthalpy(law, (; T))
        @test FD.derivative(h, T) ≈ Cp_low
        @test FD.derivative(x -> h(-x), -T) ≈ -Cp_low
    end

    # fractions at the ends of their range
    law, args = ThreePhase_HeatCapacity(), (; P = 1.0e8, T = 1200.0)
    f(ϕ_x, ϕ_gas) = compute_heatcapacity(law, (; args..., ϕ_x, ϕ_gas))
    h = 1.0e-6
    @test FD.derivative(x -> f(x, 0.2), 0.0) ≈ (f(h, 0.2) - f(0.0, 0.2)) / h rtol = 1.0e-4
    @test FD.derivative(x -> f(-x, 0.2), 0.0) ≈ -FD.derivative(x -> f(x, 0.2), 0.0)
    @test FD.derivative(x -> f(0.2, x), 0.0) ≈ (f(0.2, h) - f(0.2, 0.0)) / h rtol = 1.0e-4
    @test FD.derivative(x -> f(0.2, -x), 0.0) ≈ -FD.derivative(x -> f(0.2, x), 0.0)
    @test FD.derivative(x -> f(x, 0.5), 0.5) ≈ (f(0.5, 0.5) - f(0.5 - h, 0.5)) / h rtol = 1.0e-4
    @test isnan(f(-h, 0.2)) && isnan(f(0.2, -h)) && isnan(f(0.5, 0.5 + h)) && isnan(f(NaN, 0.2))
end

@testset "smoothed glass transition far from Tg" begin
    for (FT, ΔTg) in ((Float32, 20.0), (Float64, 20.0), (Float64, 0.5), (Float64, 1.0e-3), (Float32, 1.0e-3))
        law = T_HeatCapacity_Moitra_smoothed(; ΔTg = ΔTg * K)
        stepped = T_HeatCapacity_Moitra()
        cp(l) = T -> compute_heatcapacity(l, (; T))
        for T in FT.((298, 300, 600, 1400, 2000))
            @test cp(law)(T) ≈ cp(stepped)(T)
            @test (@inferred FD.derivative(cp(law), T)) isa FT
            @test FD.derivative(cp(law), T) ≈ FD.derivative(cp(stepped), T)
        end
    end
    # inside the transition the derivative is that of the documented formula
    law = T_HeatCapacity_Moitra_smoothed()
    glass(T) = 2020 - 0.133T + 4.54e6 / T^2 - 21100 / sqrt(T)
    melt(T) = 2150 - 0.5T
    H(T) = 1 / (1 + exp(-4 * (T - 1000) / 20))
    documented(T) = (1 - H(T)) * glass(T) + H(T) * melt(T)
    for T in (960.0, 990.0, 1000.0, 1005.0, 1040.0)
        @test compute_heatcapacity(law, (; T)) ≈ documented(T)
        @test FD.derivative(T -> compute_heatcapacity(law, (; T)), T) ≈ FD.derivative(documented, T)
        @test ustrip(J / kg / K, compute_heatcapacity(law, (; T = T * K))) ≈ documented(T)
    end
end

@testset "depth-dependent radioactive heat: units and precision of the arguments" begin
    H(law, z) = compute_radioactive_heat(law, (; z))
    default = ExpDepthDependentRadioactiveHeat()
    # lengths in different units are stored in m
    for law in (
            ExpDepthDependentRadioactiveHeat(; h_r = 10km),
            ExpDepthDependentRadioactiveHeat(; h_r = 10.0f3m),
            ExpDepthDependentRadioactiveHeat(1.0e-6Watt / m^3, 10km, 0m),
            ExpDepthDependentRadioactiveHeat(1.0f-6Watt / m^3, 10.0e3m, 0m),
        )
        @test (law.h_r.val, law.h_r.unit) == (1.0e4, m)
        @test H(law, 5.0e3) ≈ H(default, 5.0e3)
        @test H(law, 5.0km) ≈ H(default, 5.0km)
    end
    offset = ExpDepthDependentRadioactiveHeat(; h_r = 10km, z_0 = 500m)
    @test H(offset, 5.0e3) ≈ 1.0e-6 * exp(-0.45)
    # one unit is kept
    @test ExpDepthDependentRadioactiveHeat(; h_r = 10km, z_0 = 0km).h_r.unit == km
    @test ExpDepthDependentRadioactiveHeat(1.0f-6, 1.0f4, 0.0f0) isa ExpDepthDependentRadioactiveHeat{Float32}
    @test ExpDepthDependentRadioactiveHeat(1.0e-6, 10000, 0).h_r.val == 1.0e4
    # GeoUnits convert like the quantities they hold, also next to one
    H_0 = GeoUnit(1.0e-6Watt / m^3)
    for lengths in ((GeoUnit(10km), GeoUnit(500m)), (GeoUnit(10km), 500m), (10km, GeoUnit(500m)), (GeoUnit(10.0f0km), GeoUnit(500.0m)))
        law = ExpDepthDependentRadioactiveHeat(H_0, lengths...)
        @test (law.h_r.val, law.h_r.unit, law.z_0.val, law.z_0.unit) == (1.0e4, m, 500.0, m)
        @test law.h_r.isdimensional
    end
    @test ExpDepthDependentRadioactiveHeat(H_0, GeoUnit(10km), GeoUnit(1km)).z_0.unit == km
    scaled = nondimensionalize(default, GEO_units())
    @test ExpDepthDependentRadioactiveHeat(scaled.H_0, scaled.h_r, scaled.z_0) === scaled
    @test_throws "accepts arguments of types" ExpDepthDependentRadioactiveHeat(scaled.H_0, scaled.h_r, GeoUnit(1km))
    # a plain number next to a length has no unit to convert from
    message = "both have length units or both be plain numbers"
    @test_throws message ExpDepthDependentRadioactiveHeat(; h_r = 10000)
    @test_throws message ExpDepthDependentRadioactiveHeat(; z_0 = 500.0)
    @test_throws message ExpDepthDependentRadioactiveHeat(; h_r = 10K)
    @test_throws message ExpDepthDependentRadioactiveHeat(H_0, GeoUnit(1.0e4), GeoUnit(0m))
    @test_throws ArgumentError ExpDepthDependentRadioactiveHeat(; h_r = 10000)
    @test_throws "h_r > 0" ExpDepthDependentRadioactiveHeat(; h_r = -10km)
    @test compute_radioactive_heat(default, [0.0], (; T = 900.0)) ≈ [1.0e-6]
end

@testset "shear heating in-place for material parameters" begin
    materials = (
        SetMaterialParams(; Phase = 1, ShearHeat = ConstantShearheating(1.0)),
        SetMaterialParams(; Phase = 2, ShearHeat = ConstantShearheating(0.5)),
        SetMaterialParams(; Phase = 3, Density = ConstantDensity()),
    )
    fields(x) = map(v -> v .* [1.0 2.0; 3.0 4.0], x)
    τ, ε, ε_el = fields((1.0, 2.0, 3.0)), fields((1.0, 1.0, 1.0)), fields((0.1, 0.1, 0.1))
    phases = [1 2; 3 1]
    ratios = zeros(2, 2, 3)
    ratios[:, :, 1] .= 0.25
    ratios[:, :, 2] .= 0.75
    allocations(H, xs::X) where {X} = @allocated compute_shearheating!(H, xs...)
    for elastic in ((), (ε_el,))
        at(x, I) = map(y -> y[I], x)
        scalar(I, xs...) = compute_shearheating(xs..., at(τ, I), at(ε, I), map(x -> at(x, I), elastic)...)
        H = zeros(2, 2)
        for xs in ((materials[1],), (materials[3],), (materials, phases), (collect(materials), phases), (materials, ratios))
            fill!(H, NaN)
            @test compute_shearheating!(H, xs..., τ, ε, elastic...) === nothing
            for I in CartesianIndices(H)
                expected = length(xs) == 1 ? scalar(I, xs...) :
                    xs[2] === phases ? scalar(I, materials, phases[I]) :
                    scalar(I, materials, Tuple(ratios[I, :]))
                @test H[I] ≈ expected
            end
            xs[1] isa Vector && continue
            args = (xs..., τ, ε, elastic...)
            allocations(H, args)
            @test allocations(H, args) == 0
        end
    end
    H = zeros(2, 2)
    @test_throws "one dimension more" compute_shearheating!(H, materials, ratios[:, :, 1], τ, ε)
    # the same error as for the pointwise call
    law, message = ConstantShearheating(1.0), "same number of components"
    @test_throws message compute_shearheating!(H, law, τ, ε[1:2])
    @test_throws message compute_shearheating!(H, law, τ, ε, ε_el[1:2])
    @test_throws message compute_shearheating!(H, law, τ[1:2], ε, ε_el)
    @test_throws message compute_shearheating!(H, materials, phases, τ, ε[1:2])
    @test_throws DimensionMismatch compute_shearheating!(H, materials[1], τ, ε[1:2])
end

@testset "equations of the energy laws" begin
    equation(law) = string(param_info(law).Equation)
    @test occursin(raw"C_p + Q_L \frac{\partial \phi}{\partial T}", equation(Latent_HeatCapacity()))
    @test occursin(raw"H_0 \exp(", equation(ExpDepthDependentRadioactiveHeat()))
    @test startswith(strip(equation(ConstantShearheating()), '\$'), raw"H_s = \Chi")
    for law in (Latent_HeatCapacity(), ExpDepthDependentRadioactiveHeat(), ConstantShearheating())
        @test !occursin("\\\\", equation(law)) && !occursin(raw"\H", equation(law))
    end
end

@testset "shear heating: phase ratios for every material" begin
    materials = ntuple(i -> SetMaterialParams(; Phase = i, ShearHeat = ConstantShearheating(1.0)), 3)
    H, τ, ε = zeros(2, 2), ntuple(_ -> ones(2, 2), 3), ntuple(_ -> ones(2, 2), 3)
    @test_throws DimensionMismatch compute_shearheating!(H, materials, ones(2, 2, 2), τ, ε)
    @test_throws "phase ratios of 2 materials; got 3 materials" compute_shearheating!(H, materials, ones(2, 2, 2), τ, ε)
end
