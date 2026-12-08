using Test
using GeoParamsQuantities
using Unitful

const Q = GeoParamsQuantities

# Units spanning every base dimension the characteristic scales cover, plus a
# dimensionless one and compound units with negative and fractional powers.
const SAMPLE_UNITS = (
    Q.km, Q.MPa, Q.cm / Q.yr, Q.Pas, Q.J / Q.kg / Q.K, Q.mol / Q.s,
    Q.kg / Q.m^3, Q.MPa^-3 / Q.s, Unitful.NoUnits,
)

@testset "backend contract" begin

    @testset "predicates" begin
        @test Q._isquantity(3Q.km)
        @test !Q._isquantity(3.0)
        @test Q._isunit(Q.km)
        @test Q._isunit(3Q.km)
        @test !Q._isunit(3.0)
        @test Q._isdimensionless(Unitful.NoUnits)
        @test !Q._isdimensionless(Q.km)
    end

    @testset "value and unit are separable" begin
        # A quantity is a Number, so a `_unit(::Number)` fallback would shadow the
        # quantity method and silently strip units.
        for value in (3.0Q.cm / Q.yr, 10Q.MPa, 2.5Q.km, 7.0)
            @test Q._make_value(Q._ustrip(value), Q._unit(value)) == value
        end
        @test Q._unit(3.0) == Unitful.NoUnits
        @test Q._make_value([1.0, 2.0], Q.km) == [1.0Q.km, 2.0Q.km]
    end

    @testset "unit extraction accepts units, quantities and numbers" begin
        @test Q._unit_for_dimensions(Q.km) == Q.km
        @test Q._unit_for_dimensions(3Q.km) == Q.km
        @test Q._unit_for_dimensions(3.0) == Unitful.NoUnits
    end

    @testset "base-unit expansion" begin
        @test Q._expanded_value(10Q.MPa) == 1.0e7
        @test Q._expanded_value(1Q.km) == 1.0e3
        @test Q._upreferred(3.0Q.cm / Q.yr) == Unitful.upreferred(3.0Q.cm / Q.yr)
    end

    @testset "conversion" begin
        value = Unitful.upreferred(3.0Q.cm / Q.yr)
        @test Q._convert_unit(Q.cm / Q.yr, value) == Unitful.uconvert(Q.cm / Q.yr, value)
        @test Q._convert_unit(1Q.cm / Q.yr, value) == Unitful.uconvert(Q.cm / Q.yr, value)
    end

    @testset "_dimension_powers drives compute_units" begin
        scales = Q.GEO_units()
        for unit in SAMPLE_UNITS
            powers = Q._dimension_powers(unit)
            from_hook = if isempty(powers)
                1.0
            else
                prod(((name, power),) -> Q._expanded_value(getproperty(scales, name))^power, powers)
            end
            @test isapprox(from_hook, Q._ustrip(Q.compute_units(Q.GeoUnit(1.0 * unit), scales)); rtol = 1.0e-12)
        end

        @test isempty(Q._dimension_powers(Unitful.NoUnits))
        @test Q._dimension_powers(Q.km) == ((:Length, 1.0),)
    end

end
