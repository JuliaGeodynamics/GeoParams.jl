# Tests the GeoUnits
using Test
using GeoParams
using Unitful
using ForwardDiff

@testset "GeoUnits" begin
    @testset "GeoUnit conversions & equality" begin
        # special constructors
        @test GeoParams.GeoUnit(nothing).val === nothing
        @test GeoParams.GeoUnit(x -> 2x) isa GeoUnit          # function-valued
        @test GeoUnit{Float64}(5.0) isa GeoUnit

        # affine temperatures are stored in K
        @test GeoUnit(25.0C).val ≈ 298.15
        @test Unit(GeoUnit(25.0C)) == K
        @test GeoUnit([0.0, 100.0]C).val ≈ [273.15, 373.15]
        @test GeoUnit{Float32}(0.0C).val ≈ 273.15f0

        # convert from Int → Float
        @test convert(GeoUnit, Int32(5)).val === 5.0f0
        # converting a GeoUnit to a number type returns that type
        @test convert(Float32, GeoUnit(2.0)) === 2.0f0
        @test convert(Vector{Float32}, GeoUnit([1.0, 2.0])) isa Vector{Float32}
        @test convert(GeoUnit, Int32[1, 2, 3]).val == Float32[1, 2, 3]
        @test convert(GeoUnit, Int64[1, 2, 3]).val == Float64[1, 2, 3]
        @test convert(GeoUnit, [1, 2, 3]).val == [1.0, 2.0, 3.0]
        # Int32 Quantity array
        @test convert(GeoUnit, Float32[1.0, 2.0]u"m").val isa AbstractArray{Float32}

        # equality
        @test isequal(GeoUnit(5.0), 5.0)
        @test isequal(GeoUnit([1.0, 2.0]), [1.0, 2.0])
        @test isequal(GeoUnit(5.0), GeoUnit(5.0))

        # array interface
        ga = convert(GeoUnit, [1.0, 2.0, 3.0]u"m")
        @test size(ga) == (3,)
        @test ga[1] isa GeoUnit                               # getindex(Vararg{Int})
        @test convert(AbstractArray, ga) == ga.val

        # promote_rule + broadcast against a Quantity array
        @test GeoParams.promote_rule(GeoUnit, Quantity) === GeoUnit
        @test GeoUnit(2.0) .* [1.0, 2.0]u"m" == [2.0, 4.0]u"m"
    end

    @testset "Units" begin

        # test GeoUnits
        a = GeoUnit(100km)
        @test a.val == 100
        @test Unit(a) == km
        @test isdimensional(a) == true

        b = GeoUnit(100)
        @test b.val == 100
        @test Unit(b) == NoUnits
        @test isdimensional(b) == false

        a = GeoUnit((100km):(10km):(200km))
        @test a.val == 100:10:200
        @test Unit(a) == km
        @test isdimensional(a) == true

        b = GeoUnit(100:10:200)
        @test b.val == 100:10:200
        @test Unit(b) == NoUnits
        @test isdimensional(b) == false

        a = GeoUnit([100km 200km; 300km 400km])
        @test a.val == [100 200; 300 400]
        @test Unit(a) == km
        @test isdimensional(a) == true

        b = GeoUnit([100.0 200; 300 400])
        @test b.val == [100.0 200.0; 300.0 400.0]
        @test Unit(b) == NoUnits
        @test isdimensional(b) == false

        # test creating structures
        CharUnits_GEO = GEO_units(; viscosity = 1.0e19, length = 1000km)
        @test CharUnits_GEO.length == 1000km
        @test CharUnits_GEO.Pa == 10000000Pa
        @test CharUnits_GEO.Mass == 1.0e37kg
        @test CharUnits_GEO.Time == 1.0e12s
        @test CharUnits_GEO.Length == 1000000m

        CharUnits_SI = SI_units()
        @test CharUnits_SI.length == 1000m
        @test CharUnits_SI.Pa == 10Pa

        CharUnits_NO = NO_units()
        @test CharUnits_NO.length == 1
        @test CharUnits_NO.Pa == 1

        CharNothing = nothing
        # test nondimensionization of various parameters
        @test nondimensionalize(10cm / yr, CharUnits_GEO) ≈ 0.0031688087814028945 rtol = 1.0e-10
        @test nondimensionalize(10cm / yr, CharUnits_SI) ≈ 3.168808781402895e7 rtol = 1.0e-10
        @test nondimensionalize(10cm / yr, CharNothing) == 10
        # test the same nondimensionalisation if giving a GeoUnit as input:
        @test NumValue(nondimensionalize(GeoUnit(10cm / yr), CharUnits_GEO)) ≈
            0.0031688087814028945 rtol = 1.0e-10
        @test NumValue(nondimensionalize(GeoUnit(10cm / yr), CharUnits_SI)) ≈
            3.168808781402895e7 rtol = 1.0e-10

        A = 10MPa * s^(-1)   # should give 1e12 in ND units
        @test nondimensionalize(A, CharUnits_GEO) ≈ 1.0e12

        A1 = 10MPa * s^(-1)
        @test nondimensionalize(A1, CharNothing) == 10

        B = GeoUnit(10MPa * s^(-1))
        @test nondimensionalize(B, CharUnits_GEO) ≈ 1.0e12

        A = 10Pa^1.2 * s^(-1)
        @test nondimensionalize(A, CharUnits_GEO) ≈ 39810.71705534975

        CharUnits = GEO_units(; viscosity = 1.0e23, length = 100km, stress = 0.00371MPa)
        @test nondimensionalize(A, CharUnits) ≈ 1.40403327e16

        A = (1.58 * 10^(-25)) * Pa^(-4.2) * s^(-1)        # calcite
        @test nondimensionalize(A, CharUnits_GEO) ≈ 3.968780561785161e16

        # the characteristic amount of substance makes the gas constant 1
        R = 8.31446261815324u"J/mol/K"
        @test nondimensionalize(R, CharUnits_SI) ≈ 1
        @test nondimensionalize(R, CharUnits_GEO) ≈ 1
        E = 530u"kJ/mol"
        @test dimensionalize(nondimensionalize(E, CharUnits_GEO), u"kJ/mol", CharUnits_GEO) ≈ E

        # test Dimensionalize in case we provide a number and units
        v_ND = nondimensionalize(3cm / yr, CharUnits_GEO)
        @test dimensionalize(v_ND, cm / yr, CharUnits_GEO) == 3.0cm / yr
        @test ustrip(dimensionalize(v_ND, cm / yr, CharUnits_GEO)) == udim(v_ND, cm / yr, CharUnits_GEO)
        @test dimensionalize_and_strip(v_ND, cm / yr, CharUnits_GEO) == udim(v_ND, cm / yr, CharUnits_GEO)
        @test (@dimstrip v_ND cm / yr CharUnits_GEO) == udim(v_ND, cm / yr, CharUnits_GEO)

        # test error handling
        @test_throws ArgumentError nondimensionalize(5, CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize(5.0e0, CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize([10 1; 20 30.0], CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize([], CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize(Float64[], CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize((10, 1), CharUnits_GEO)
        @test_throws ArgumentError nondimensionalize((10.0e0, 1.0e0), CharUnits_GEO)
        # this tests the warning message
        @test (@test_logs (:warn, "The input parameter is not being nondimensionalized, as no characteristic units are given") nondimensionalize(10cm / yr, CharNothing)) == 10
        # @test (@test_logs (:warn,"The input parameter is not being nondimensionalized, as no characteristic units are given") min_level=Logging.Warn nondimensionalize(10cm / yr, CharNothing)) == 10

        # Test the GeoUnit struct
        x = GeoUnit(8.1cm / yr)
        @test x.val == 8.1
        x_ND = nondimensionalize(x, CharUnits_GEO)
        @test x_ND ≈ 0.002566735112936345 rtol = 1.0e-8        # nondimensionalize a single value
        x_dim = dimensionalize(x, CharUnits_GEO)
        @test x_dim.val == 8.1                              # Dimensionalize again

        y = x + 2cm / yr
        @test y.val == 10.1                            # errors

        xx = GeoUnit([8.1cm / yr; 10cm / yr])
        @test xx.val == [8.1; 10]
        yy = xx / (1cm / yr)                                         # transfer to no-unt

        z = GeoUnit([100.0km 1000km 11km; 10km 2km 1km])       # array
        @test z / 1km == [100.0 1000.0 11.0; 10.0 2.0 1.0]    # The division by 1km transfer it to a GeoUnit structure with no units; the multiplying with a float creates a float array

        x = Vector(1:10) * km
        zz = GeoUnit(x)
        @test zz / 1km == 1:10

        # Test non-dimensionalisation if z is an array
        z_ND = nondimensionalize(z, CharUnits_GEO)
        @test z_ND.val == [0.1 1.0 0.011; 0.01 0.002 0.001]
        @test isdimensional(z_ND) == false

        z_D = dimensionalize(z_ND, CharUnits_GEO)
        @test z_D.val == [100 1000 11; 10 2 1]          # transform back
        @test isdimensional(z_D) == true

        # test extracting a value from a GeoUnit array
        @test NumValue(z_D[2, 2]) == 2.0

        # test setting a new value
        z_D[2, 1] = 3
        @test z_D[2, 1].val == 3.0

        # Conversion to different units
        @test convert(GeoUnit, Float64(10.1)).val == 10.1
        @test convert(GeoUnit, Vector(10.1:0.1:20)).val == 10.1:0.1:20
        @test Unit(convert(GeoUnit, 10km / s)) == km / s
        @test convert(Float64, GeoUnit(10.2)) == 10.2
        @test_throws MethodError convert(Float64, GeoUnit([10.2 11.2]))   # use NumValue to strip an array
        @test convert(Matrix{Float64}, GeoUnit([10.2 11.2])) == [10.2 11.2]

        a = GeoUnit(3km)
        b = GeoUnit(2000m)
        @test a - b == GeoUnit(1000m)

        CharUnits = SI_units()
        c = nondimensionalize(a, CharUnits)
        d = nondimensionalize(b, CharUnits)
        @test NumValue(c - d) == 1.0

        # test various calculations (using arrays with and without units)
        T_vec = (273K):(10K):(500K)        # using units
        T = 400.0K               # Unitful quantity
        T_nd = 10:10:200            # no units
        α = GeoUnit(3.0e-5 / K)
        T₀ = GeoUnit(293K)
        ρ₀ = GeoUnit(3300kg / m^3)

        T_geo = GeoUnit(400K)
        T_f = 400

        # Calculations with two GeoUnits
        t = T_geo + T₀
        @test isa(t, GeoUnit)    # addition
        @test Unit(t) == K
        @test t ≈ 693.0

        t = T_geo - T₀
        @test isa(t, GeoUnit)    # subtraction
        @test t ≈ 107
        @test Unit(t) == K

        t = T_geo * T₀
        @test isa(t, GeoUnit)    # multiplication
        @test t ≈ 117200.0
        @test Unit(t) == K^2

        t = T_geo / T₀
        @test isa(t, GeoUnit)    # division
        @test t ≈ 1.3651877133105803
        @test Unit(t) == NoUnits

        # Case in which one of them is a Unitful quantity
        t = T + T₀
        @test isa(t, Quantity)    # addition
        @test t == 693K

        t = T - T₀
        @test isa(t, Quantity)    # subtraction
        @test t ≈ 107K

        t = T * T₀
        @test isa(t, Quantity)    # multiplication
        @test t ≈ 117200.0K^2

        t = T / T₀
        @test isa(t, Float64)    # division
        @test t ≈ 1.3651877133105803

        # case in which one of them is a Float
        t = T_f + T₀
        @test isa(t, Float64)    # addition
        @test t == 693

        t = T_f - T₀
        @test isa(t, Float64)    # subtraction
        @test t ≈ 107

        t = T_f * T₀
        @test isa(t, Float64)    # multiplication
        @test t ≈ 117200.0

        t = T_f / T₀
        @test isa(t, Float64)    # division
        @test t ≈ 1.3651877133105803

        # case in which one of them is an array with Floats
        t = T_nd + T₀
        @test isa(t, AbstractArray)    # addition
        @test t == 303.0:10.0:493.0

        t = T_nd - T₀
        @test isa(t, AbstractArray)    # subtraction
        @test t == -283.0:10.0:-93.0

        t = T_nd * T₀
        @test isa(t, AbstractArray)    # multiplication
        @test t == 2930.0:2930.0:58600.0

        t = T_nd / T₀
        @test isa(t, AbstractArray)    # division
        @test t ≈ 0.034129692832764506:0.034129692832764506:0.6825938566552902

        # case in which one of them is an array with Quantities
        t = T_vec + T₀
        @test isa(t, AbstractArray)    # addition
        @test t == (566.0:10.0:786.0)K

        t = T_vec - T₀
        @test isa(t, AbstractArray)    # subtraction
        @test t == (-20.0:10.0:200.0)K

        t = T_vec * T₀
        @test isa(t, AbstractArray)    # multiplication
        @test t == (79989.0:2930.0:144449.0) * K^2

        t = T_vec / T₀
        @test isa(t, AbstractArray)    # division
        @test t ≈ 0.931740614334471:0.034129692832764506:1.68259385665529

        ρ = ρ₀ * (1.0 .- α * (T - T₀))  # The second expression is turned into a GeoUnit, so ρ should be GeoUnits
        @test ρ ≈ 3289.4069999999997

        ρ = ρ₀ * (1.0 .- α * (T_nd - T₀))  # The second expression is turned into a GeoUnit, so ρ should be GeoUnits
        @test ρ ≈ 3328.017:-0.99:3309.207

        # test conversion:
        b = convert(GeoUnit{Float64}, 3300kg / m^3)
        @test b.val == 3300.0

        c = convert(GeoUnit{Float32}, 3300.0kg / m^3)
        @test c.val == 3300.0f0

        d = convert(GeoUnit{Float32}, 100)
        @test d.val == 100.0f0

        d = convert(GeoUnit{Float64}, 100)
        @test d.val == 100.0

        d = convert(GeoUnit{Float64}, [100 200])
        @test d.val == [100.0 200.0]

        # test broadcasting with float and unit arrays
        ar = [1.0 2; 4 5]            # Float array
        ar1 = [1.0km 2km; 4km 5km]    # Unit array
        test = GeoUnit(10km)

        @test ar .+ test == [11.0 12.0; 14.0 15.0]
        @test test .- ar == [9.0 8.0; 6.0 5.0]
        @test test .* ar1 == [10.0km^2 20.0km^2; 40.0km^2 50.0km^2]
        @test ar ./ ar1 == [1 / km 1 / km; 1 / km 1 / km]

        # The way we define different structures heavily affects the number of allocs
        # that are done while computing with parameters defined within the struct
        struct ConDensity   # 1 allocation
            ρ::Float64
        end

        # Define struct with types and dimensions
        struct ConDensity1{T} <: AbstractMaterialParam  # 1 allocation
            test::String
            ρ::GeoUnit{T}
            v::GeoUnit{T}
        end

        struct ConDensity2 <: AbstractMaterialParam # 3001 allocation
            test::String
            ρ::GeoUnit
            v::GeoUnit
        end

        # No type info
        mutable struct ConDensity3 <: AbstractMaterialParam  # 3001 allocation
            test::String
            ρ::GeoUnit
        end

        # add type info in name, but no default values (GeoUnit{T}, is still NOT concrete, dont use this definition)
        mutable struct ConDensity4{T <: AbstractFloat} <: AbstractMaterialParam  # 1 allocation
            test::String
            ρ::GeoUnit{T}
            v::GeoUnit{T}
        end

        # use keywords, but no info about type
        Base.@kwdef struct ConDensity5 <: AbstractMaterialParam # 3001 allocation
            test::String = ""
            ρ::GeoUnit = GeoUnit(3300.1kg / m^3)
            v::GeoUnit = GeoUnit(100 / s)
        end

        # This is slow
        Base.@kwdef struct ConDensity6 <: AbstractMaterialParam # 3001 allocation
            test::String = ""
            ρ::GeoUnit = GeoUnit(3300.1kg / m^3)
            v::GeoUnit = GeoUnit(100 / s)
        end

        # Here, we indicate the type:
        Base.@kwdef struct ConDensity7{T} <: AbstractMaterialParam # 1 allocation
            test::String = ""
            ρ::GeoUnit{T} = GeoUnit(3300.1kg / m^3)
            v::GeoUnit{T} = GeoUnit(100 / s)
        end

        # This seems to work, but has 3001 allocations
        Base.@kwdef struct ConDensity8 <: AbstractMaterialParam # 3001 allocation
            test::String = ""
            ρ::GeoUnit = 3300.1kg / m^3
            v::GeoUnit = 100 / s
        end

        # No allocations (ρ and v have concrete types this time), and is the
        # preferred way to use it within GeoParams
        Base.@kwdef struct ConDensity9{U1, U2} <: AbstractMaterialParam # 1 allocation
            test::String = ""
            ρ::U1 = 3300.1kg / m^3
            v::U2 = 100.0m / s
        end

        rho = ConDensity(3300.1)
        rho1 = ConDensity1("t", GeoUnit(3300.1kg / m^3), GeoUnit(100 / s))
        rho2 = ConDensity2("t", 3300.1kg / m^3, GeoUnit(100km / s))
        rho3 = ConDensity3("t", 3300.1kg / m^3)
        rho4 = ConDensity4("t", GeoUnit(3300.1kg / m^3), GeoUnit(100 / s))
        rho5 = ConDensity5(; test = "t")
        rho6 = ConDensity6("t", GeoUnit(3300.1kg / m^3), GeoUnit(100 / s))
        rho7 = ConDensity7()
        rho8 = ConDensity8()
        rho9 = ConDensity9(; ρ = 2800kg / m^3)
        rho9_ND = nondimensionalize(rho9, GEO_units()) # this is type stable, unlike with the rho* variables above
        rho9_1 = nondimensionalize(rho9, CharNothing)
        rho1_1 = nondimensionalize(rho1, CharNothing)
        @test rho9 == rho9_1
        @test rho1 == rho1_1
        # test automatic nondimensionalization of a MaterialsParam struct:
        CD = GEO_units()
        rho2_ND = nondimensionalize(rho2, CD) # type unstable...
        @test rho2_ND.ρ ≈ 3.3000999999999995e-18
        @test rho2_ND.v ≈ 9.999999999999999e11

        b = 20.1
        c = 10.1
        r = 0.0

        # Simple function to test speed
        function f!(r, x, y)
            for i in 1:1000
                r += x.ρ * GeoUnit(y)          # compute
            end
            return r
        end

        function g!(r, x, y)
            for i in 1:1000
                r += x.Density[1].ρ * y          # compute
            end
            return r
        end

        #Phase1 = SetMaterialParams(Name="test1", Phase=22, Density  = ConDensity9())

        #=
        # testing speed (# of allocs)
        r = GeoUnit(0.0)
        @btime f!($r, $rho,  $c)    # 1 allocations
        @btime f!($r, $rho1, $c)    # 1 allocation
        @btime f!($r, $rho2, $c)    # 3001 allocations
        @btime f!($r, $rho3, $c)    # 3001 allocations
        @btime f!($r, $rho4, $c)    # 1 allocation
        @btime f!($r, $rho5, $c)    # 3001 allocation
        @btime f!($r, $rho6, $c)    # 3001 allocation (so also with keywords, it is crucial to indicate the type)
        @btime f!($r, $rho7, $c)    # 1 allocation (shows that we the variables are not of concrete types)
        @btime f!($r, $rho8, $c)    # 3001 allocation
        @btime f!($r, $rho9, $c)    # 0 allocations
        @btime f!($r, $rho9_ND, $c)
        =#

        # test arrays of parameters
        param = (100km, 800 / s)
        param1 = (GeoUnit(100km), GeoUnit(800 / s))
        g = GEO_units()

        p_nd = nondimensionalize(param, g)
        @test p_nd == (0.1, 8.0e15)

        p1_nd = nondimensionalize(param1, g)

        # Test multiplication/division of GeoUnits in dimensional and non-dimensional from
        # This addresses issue #125
        CharDim = GEO_units(length = 40km, viscosity = 1.0e20Pa * s)
        GeoTherm = GeoUnit(30K / 1km)
        GeoTherm_nd = nondimensionalize(GeoTherm, CharDim)
        GeoTherm_dim = dimensionalize(GeoTherm_nd, CharDim)
        @test GeoTherm == GeoTherm_dim
        @test Unit(GeoTherm_nd) == K / km

        length = GeoUnit(1km)
        length_nd = nondimensionalize(length, CharDim)
        T = length * GeoTherm
        @test T == GeoUnit(30K)
        @test Unit(T) == K


        T_nd = length_nd * GeoTherm_nd
        @test Unit(T) == K
        @test Unit(T_nd + T_nd) == K
        @test Unit(T_nd - T_nd) == K
        @test Unit(T_nd * T_nd) == K * K

        T_gradients_Kkm = GeoUnit(30K) / GeoUnit(1km)
        @test T_gradients_Kkm == GeoUnit(0.03K / m)
        T_gradients_Ckm = (GeoUnit(30C) - GeoUnit(0C)) / GeoUnit(1km)
        @test T_gradients_Ckm == GeoUnit(0.03K / m)

        # MWE of @aelligp
        CharDim = GEO_units(length = 40km, viscosity = 1.0e20Pa * s)
        Depth = GeoUnit(Array(0km:1km:10km))
        Depth_nondim = nondimensionalize(Depth, CharDim)
        Depth_nothing = nondimensionalize(Depth, CharNothing)
        @test Depth_nothing.val == 0:1:10

        Geotherm = nondimensionalize(GeoUnit(30K / 1km), CharDim)
        Geotherm_C = nondimensionalize(GeoUnit(30C) - GeoUnit(0C), CharDim) / nondimensionalize(GeoUnit(1km), CharDim)

        Gradient_K = nondimensionalize(GeoUnit(273.15K), CharDim) .+ Geotherm * Depth_nondim
        Temp_K_dim = dimensionalize(Gradient_K, CharDim)
        @test all(Temp_K_dim.val .≈ (Depth.val .* 30 .+ 273.15))

        Gradient_C = nondimensionalize(GeoUnit(0C), CharDim) .+ Geotherm_C * Depth_nondim
        Temp_C_dim = dimensionalize(Gradient_C, CharDim)   # °C inputs are stored and returned in K
        @test all(Temp_C_dim.val .≈ (Depth.val .* 30 .+ 273.15))

        # Test show methods dont crash
        @test repr("text/plain", GeoUnit(100km)) isa String
        @test repr("text/plain", GEO_units(; length = 1.0e-2m, temperature = 1273.15K)) isa String

        # iterate: first element should be a GeoUnit, not the integer index
        arr_gu = GeoUnit(Array(0km:1km:3km))
        items = collect(arr_gu)
        @test items[1] isa GeoUnit
        @test items[1].val == 0.0
        @test items[2].val == 1.0
        @test Unit(items[1]) == km

        # broadcasted GeoUnit .op GeoUnit: unit of result must be correct for * and /
        CharDim = GEO_units(length = 40km, viscosity = 1.0e20Pa * s)
        len_nd = nondimensionalize(GeoUnit(1km), CharDim)
        therm_nd = nondimensionalize(GeoUnit(30K / 1km), CharDim)
        @test Unit(len_nd .+ len_nd) == Unit(len_nd)
        @test Unit(len_nd .- len_nd) == Unit(len_nd)
        @test Unit(len_nd .* therm_nd) == K
        @test (len_nd ./ len_nd).val ≈ 1.0

        # dimensionalize(::AbstractMaterialParamsStruct) must set Nondimensional = false
        Phase = SetMaterialParams(; Name = "test", Phase = 1, Density = ConstantDensity())
        Phase_nd = nondimensionalize(Phase, CharDim)
        @test Phase_nd.Nondimensional == true
        Phase_dim = dimensionalize(Phase_nd, CharDim)
        @test Phase_dim.Nondimensional == false
    end

    @testset "mixed-precision constructors" begin
        # a Float32 keyword among Float64 defaults promotes instead of recursing
        @test LinearViscous(; η = 1.0f20).η.val isa Float64
        @test PT_Density(; ρ0 = 2900.0f0kg / m^3).ρ0.val isa Float64
        @test DruckerPrager(; C = 1.0f7Pa).C.val isa Float64
        @test MeltingParam_Quadratic(; T_s = 963.0f0K).T_s.val isa Float64
        # uniform Float32 input stays Float32
        @test LinearViscous(; η = 1.0f20, η_val = 1.0f0).η.val isa Float32
        @test ConstantDensity(; ρ = 2900.0f0kg / m^3).ρ.val isa Float32
        @test_throws "no ConstantDensity constructor accepts arguments" ConstantDensity("oops")
    end

    @testset "GeoUnit integer-quantity constructors" begin
        # integer-quantity GeoUnit constructors -> promoted to Float64
        @test GeoUnit(Int32(2)u"Pa") isa GeoUnit
        @test GeoUnit(Int64(2)u"Pa") isa GeoUnit
        @test GeoUnit([Int32(2), Int32(3)]u"Pa") isa GeoUnit
        @test GeoUnit([Int64(2), Int64(3)]u"Pa") isa GeoUnit
    end

    @testset "nondimensionalize dispatch variants" begin
        CharDim = GEO_units()
        # quantity / array / tuple with characteristic units
        @test nondimensionalize(10.0u"Pa", CharDim) isa Number
        @test nondimensionalize([1.0, 2.0]u"Pa", CharDim) isa AbstractArray
        @test nondimensionalize((1.0u"Pa", 2.0u"Pa"), CharDim) isa Tuple
        # no characteristic units -> returned (with a warning) unchanged
        @test nondimensionalize(GeoParams.GeoUnit(1.0u"Pa"), nothing) isa GeoParams.GeoUnit
        @test nondimensionalize([1.0, 2.0], nothing) isa AbstractArray
        # missing units where they are required -> throws
        @test_throws ArgumentError nondimensionalize(1.0, CharDim)
        @test_throws ArgumentError nondimensionalize((1.0, 2.0), CharDim)
        # float array without units where units are required -> throws
        @test_throws ArgumentError nondimensionalize([1.0, 2.0], CharDim)
        # GeoUnit show + indexing
        g = GeoParams.GeoUnit([1.0 2.0; 3.0 4.0]u"Pa")
        @test sprint(show, g) isa String
        @test g[1, 2] isa GeoParams.GeoUnit
    end

    @testset "GeoUnit show & dimensionalize" begin
        CharDim = GEO_units()
        # show: dimensional and nondimensional branches + the GeoUnits container
        @test sprint(show, GeoParams.GeoUnit(1.0u"Pa")) isa String   # dimensional branch
        @test sprint(show, GeoParams.GeoUnit(2.0)) isa String        # nondimensional branch
        @test sprint(show, CharDim) isa String

        # dimensionalize round-trips nondimensionalize for a GeoUnit
        nd = nondimensionalize(GeoParams.GeoUnit(1.0e6u"Pa"), CharDim)
        dim = dimensionalize(nd, CharDim)
        @test ustrip(GeoParams.Value(dim)) ≈ 1.0e6 rtol = 1.0e-9
    end

    @testset "GeoUnit arithmetic & broadcasting" begin
        G = GeoParams.GeoUnit
        gu = G(2.0u"Pa")
        gu2 = G(3.0)
        # GeoUnit <op> Quantity (returns a Quantity)
        @test gu * 3.0u"Pa" == 6.0u"Pa^2"
        @test 3.0u"Pa" * gu == 6.0u"Pa^2"
        # GeoUnit <op> plain array -> values only (no units)
        @test gu2 * [1.0, 2.0] == [3.0, 6.0]
        @test [1.0, 2.0] * gu2 == [3.0, 6.0]
        # GeoUnit broadcast with a Quantity array -> keeps units
        @test gu2 .* [1.0u"Pa", 2.0u"Pa"] == [3.0u"Pa", 6.0u"Pa"]
        @test [1.0u"Pa", 2.0u"Pa"] .* gu2 == [3.0u"Pa", 6.0u"Pa"]
    end

    @testset "dimensionalize laws with tuples of GeoUnits" begin
        near(x, y) = x == y
        # a unitless value is the same number whether or not it is marked as dimensional
        near(x::GeoUnit, y::GeoUnit) =
            (Unit(y) == NoUnits || isdimensional(x) == isdimensional(y)) &&
            Unit(x) == Unit(y) && isapprox(x.val, y.val; rtol = 100eps(typeof(y.val)))
        near(x::Tuple, y::Tuple) = length(x) == length(y) && all(map(near, x, y))
        near(x::AbstractFloat, y::AbstractFloat) = isapprox(x, y; rtol = 100eps(typeof(y)))

        oxd_wt = (62.4, 0.55, 20.01, 0.03, 3.22, 9.08, 3.52, 0.93, 2.0)
        ρ(law, F) = compute_density(law, (; P = F(1.0e8), T = F(1473.15), mH2O = F(0.05)))
        ε(law, F) = compute_εII(law, F(1.0e6); T = F(1473.15), mH2O = F(0.05))
        CD2 = GEO_units(; length = 10km, viscosity = 1.0e19Pas, stress = 1MPa, temperature = 800C)
        for CD in (GEO_units(), CD2), F in (Float64, Float32),
                (law, f) in (
                    (Melt_DensityX(), ρ), (Melt_DensityX(; oxd_wt), ρ),
                    (GiordanoMeltViscosity(), ε), (GiordanoMeltViscosity(; oxd_wt, η0 = 10Pas), ε),
                )

            p = convert_precision(F, law)
            nd = nondimensionalize(p, CD)
            dim = @inferred dimensionalize(nd, CD)
            for name in fieldnames(typeof(p))
                @test near(getfield(dim, name), getfield(p, name))
            end
            @test typeof(dim) === typeof(nd)
            @test f(dim, F) isa F
            @test f(dim, F) ≈ f(p, F) rtol = 1000eps(F)
            # a dimensional law is returned with the same fields
            @test all(near(getfield(dimensionalize(p, CD), name), getfield(p, name)) for name in fieldnames(typeof(p)))
        end
    end

    @testset "dimensionalize (value, unit, CharDim) forms" begin
        CharDim = GEO_units()
        # 3-arg dimensionalize of a bare nondimensional value back to a unit
        @test dimensionalize(0.1, u"Pa", CharDim) ≈ 1.0e6u"Pa" rtol = 1.0e-12
        @test GeoParams.udim(0.1, u"Pa", CharDim) ≈ 1.0e6 rtol = 1.0e-12
        # no characteristic units -> returned (with a warning) un-dimensionalized
        @test dimensionalize(0.1, u"Pa", nothing) == 0.1
    end

    @testset "characteristic values beyond the range of the parameter type" begin
        CD = GEO_units()
        @test ustrip(CD.Mass) > floatmax(Float32)

        # quantities, arrays and laws keep their precision and follow the Float64 result
        @test nondimensionalize(3.0f3kg / m^3, CD) ≈ 3.0f-18
        @test nondimensionalize(3.0f3kg / m^3, CD) isa Float32
        @test nondimensionalize([3.0f3, 0.0f0]kg / m^3, CD) ≈ Float32[3.0e-18, 0]
        ρ = GeoUnit(Float32[3000, 0]kg / m^3)
        ρ_nd = @inferred nondimensionalize(ρ, CD)
        @test ρ_nd.val ≈ Float32[3.0e-18, 0]
        @test (@inferred dimensionalize(ρ_nd, CD)).val ≈ ρ.val
        @test compute_units(GeoUnit(1.0f0kg / m^3), CD) ≈ 1.0f21kg / m^3
        @test compute_units(GeoUnit(1.0f0kg / m^3), CD) isa Quantity{Float32}
        @test_throws "characteristic value of kg is outside the range of Float32" compute_units(GeoUnit(1.0f0kg), CD)

        for law in (PT_Density(), PowerlawViscous(), ConstantElasticity(), T_Conductivity_Whittington(), DruckerPrager())
            law32 = convert_precision(Float32, law)
            nd = nondimensionalize(law, CD)
            nd32 = @inferred nondimensionalize(law32, CD)
            back = @inferred dimensionalize(nd32, CD)
            for name in fieldnames(typeof(law))
                x = getfield(law, name)
                x isa GeoUnit || continue
                @test getfield(nd32, name).val isa Float32
                @test getfield(nd32, name).val ≈ getfield(nd, name).val rtol = 1.0e-5
                @test getfield(back, name).val ≈ x.val rtol = 1.0e-5
            end
        end

        # Float32 characteristic values: the mass is their product
        for units in (GEO_units, SI_units)
            a = units(; length = 1.0f3m, stress = 1.0f7Pa, temperature = 1.0f3K, viscosity = 1.0f20Pas)
            b = units(; length = 1.0e3m, stress = 1.0e7Pa, temperature = 1.0e3K, viscosity = 1.0e20Pas)
            @test a.Mass ≈ b.Mass rtol = 1.0e-6
            @test nondimensionalize(3.0e3kg / m^3, a) ≈ nondimensionalize(3.0e3kg / m^3, b) rtol = 1.0e-6
        end
        # characteristic values are divisors
        for units in (GEO_units, SI_units), bad in ((; length = -10km), (; stress = 0MPa), (; viscosity = Inf * Pa * s), (; temperature = -300C))
            @test_throws "characteristic values must be finite and positive; got $(only(keys(bad)))" units(; bad...)
        end
        @test_throws "got length = 0" NO_units(; length = 0)
        @test GEO_units(; temperature = 0C).K == 273.15K
        # integer characteristic lengths: the volume exceeds typemax(Int64)
        @test GEO_units(; length = 2900km).volume ≈ 2.4389e19m^3
        @test SI_units(; length = 2900km).volume ≈ 2.4389e19m^3

        # powers of the characteristic mass and time leave the Float64 range, their product does not
        for n in (8, 10, 20)
            @test nondimensionalize(1.0e-20Pa^(-n) / s, CD) ≈ exp10(7.0 * n - 7) rtol = 1.0e-11
            @test dimensionalize(exp10(7.0 * n - 7), Pa^(-n) / s, CD) ≈ 1.0e-20Pa^(-n) / s rtol = 1.0e-11
        end
    end

    @testset "results beyond the range of the parameter type throw" begin
        CD = GEO_units()
        @test_throws "outside the range of Float32" nondimensionalize(1.0f0kg / m^3 * 1.0f-30, CD)
        @test_throws "outside the range of Float32" nondimensionalize(1.0f35Pa^-1, CD)
        @test_throws "outside the range of Float32" nondimensionalize(GeoUnit([1.0f0, 1.0f35] / Pa), CD)
        @test_throws "outside the range of Float64" nondimensionalize(1.0e303Pa^-1, CD)
        @test_throws "outside the range of Float32" nondimensionalize(ForwardDiff.Dual(1.0f35, 1.0f0) / Pa, CD)

        # a subnormal result has lost digits; the characteristic density is 1e21 kg/m^3
        @test_throws "outside the range of Float32" nondimensionalize(1.0f-18kg / m^3, CD)
        @test_throws "outside the range of Float32" nondimensionalize(GeoUnit(Float32[1, 1.0e-18]kg / m^3), CD)
        @test nondimensionalize(1.0f-16kg / m^3, CD) ≈ 1.0f-37
        @test nondimensionalize(1.0e-18kg / m^3, CD) ≈ 1.0e-39
        @test_throws ["ConstantDensity.ρ", "outside the range of Float32"] nondimensionalize(ConstantDensity(; ρ = 1.0f-18kg / m^3), CD)
        nd = GeoUnit{Float32, typeof(Pa^-1)}(1.0f-32, Pa^-1, false)
        @test_throws "outside the range of Float32" dimensionalize(nd, CD)

        # laws name the parameter, through every enclosing law
        law = DislocationCreep(; n = 5.0f0, r = 0.0f0, A = 1.0f0Pa^-5.0f0 / s, E = 4.0f5J / mol, V = 0.0f0m^3 / mol, R = 8.3145f0J / mol / K)
        @test_throws ["DislocationCreep.A", "outside the range of Float32"] nondimensionalize(law, CD)
        @test_throws ["MeltWeakening.law: DislocationCreep.A"] nondimensionalize(MeltWeakening(law; α = 1.0f0), CD)
        nd = nondimensionalize(DislocationCreep(; A = 1.0e-55Pa^-3.5 / s, n = 3.5), CD)
        nd32 = convert_precision(Float32, nd)
        @test_throws ["DislocationCreep.A", "outside the range of Float32"] dimensionalize(nd32, CD)
        # each molar weight, about 1e-37, fits; the sum over their inverses does not
        melt = convert_precision(Float32, Melt_DensityX())
        @test_throws "Melt_DensityX cannot compute the mean molar weight in Float32" nondimensionalize(melt, SI_units())
        @test isfinite(nondimensionalize(melt, CD).sum_XMW.val)
        # a law that is switched off stays so, and non-finite values are not the conversion's doing
        off = DislocationCreep(; A = 0.0Pa^-3.5 / s, n = 3.5)
        @test iszero(nondimensionalize(off, CD).A.val)
        @test nondimensionalize(Inf32 * Pa, CD) === Inf32
        @test isnan(nondimensionalize(NaN32 * Pa, CD))
    end

    @testset "NO_units cannot scale dimensional values" begin
        CD = NO_units()
        msg = "NO_units() cannot scale dimensional values"
        @test_throws msg nondimensionalize(10.0Pa, CD)
        @test_throws ["PT_Density.ρ0", msg] nondimensionalize(PT_Density(), CD)
        @test_throws msg dimensionalize(2.0, Pa, CD)
        @test_throws msg compute_units(GeoUnit(1.0Pa), CD)
    end

    @testset "laws with a dual number in one parameter" begin
        d(f, x) = ForwardDiff.derivative(f, x)
        fd(f, x) = (h = 1.0e-6 * x; (f(x + h) - f(x - h)) / 2h)
        ϕ = 0.5
        for (f, x) in (
                (x -> PowerLawPermeability(; c = x, n = 3)(; ϕ), 1.0),
                (x -> PowerLawPermeability(; c = 1.0, n = x)(; ϕ), 3.0),
                (x -> PowerLawPermeability(; c = 1.0, n = x)(; ϕ), 1.0),
                (x -> HazenPermeability(; C = x)(; ϕ), 1.0),
                (x -> CarmanKozenyPermeability(; n = x)(; ϕ), 3.0),
                (x -> compute_density(PT_Density(; ρ0 = x * kg / m^3), (; T = 1000.0, P = 1.0e9)), 2900.0),
                (x -> compute_density(PT_Density(; α = x / K), (; T = 1000.0, P = 1.0e9)), 3.0e-5),
                (x -> compute_εII(PowerlawViscous(; n = x), 2.0e18), 2.0),
                (x -> compute_heatcapacity(T_HeatCapacity_Whittington(; a1 = x * J / mol / K), (; T = 900.0)), 199.5),
                (x -> compute_conductivity(T_Conductivity_Whittington(; a1 = x * J / mol / K), (; T = 900.0)), 199.5),
                (x -> compute_meltfraction(MeltingParam_Quadratic(; T_s = x * K), (; T = 1100.0)), 963.15),
                (x -> compute_yieldfunction(DruckerPrager(; C = x * Pa); P = 1.0e7, τII = 1.0e7), 1.0e7),
                (x -> SetConstantElasticity(; G = x * Pa, ν = 0.25).Kb.val, 5.0e10),
                (x -> nondimensionalize(PT_Density(; ρ0 = x * kg / m^3), GEO_units()).ρ0.val, 2900.0),
            )
            @test d(f, x) ≈ fd(f, x) rtol = 1.0e-6
            @test d(f, x) != 0
        end
        # nested derivatives: ∂²(c ϕⁿ)/∂c∂n
        @test d(n -> d(c -> PowerLawPermeability(; c, n)(; ϕ), 1.0), 3.0) ≈
            d(n -> PowerLawPermeability(; c = 1.0, n)(; ϕ), 3.0)

        dual(x) = ForwardDiff.Dual(x, 1.0)
        law = @inferred GeoParams.promote_construct(PowerLawPermeability, dual(1.0), 1.0m^2, 3, 0.1)
        @test all(getfield(law, i).val isa typeof(dual(1.0)) for i in 1:4)
        law = @inferred GeoParams.promote_construct(PowerLawPermeability, 1.0f0, 1.0m^2, 3, 0.1)
        @test all(getfield(law, i).val isa Float64 for i in 1:4)
        law = @inferred GeoParams.promote_construct(PT_Density, 2900 // 1 * kg / m^3, 3.0e-5 / K, 1.0e-9 / Pa, 0.0K, 0.0Pa)
        @test law.ρ0.val === 2900.0
    end
end

@testset "range of the characteristic values" begin
    # integers: the volume exceeds typemax(Int64)
    CD = NO_units(; length = 2900000, stress = 3, temperature = 2)
    @test CD.volume ≈ 2.4389e19
    @test CD.length === 2900000
    @test (CD.m, CD.K, CD.Pa, CD.s) === (2.9e6, 2.0, 3.0, 1 / 3)
    # scales derived from valid input: the time and the mass
    message = "the characteristic values give s = Inf"
    @test_throws message SI_units(; viscosity = 1.0e300Pas, stress = 1.0e-20Pa)
    @test_throws message GEO_units(; viscosity = 1.0e300Pas, stress = 1.0e-20Pa)
    @test_throws message NO_units(; viscosity = 1.0e300, stress = 1.0e-20)
    @test_throws "give kg = Inf" SI_units(; viscosity = 1.0e200Pas)
    @test_throws "give s = 0.0" SI_units(; viscosity = 1.0e-300Pas, stress = 1.0e100Pa)
    @test_throws ArgumentError SI_units(; viscosity = 1.0e200Pas)
end
