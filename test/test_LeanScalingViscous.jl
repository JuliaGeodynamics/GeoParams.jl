using Test, GeoParams
include("lean_golden/common.jl")

# The scaled law at scaled inputs, scaled back, gives the golden value of the law in SI units.
@testset "Lean conformance: nondimensional $name" for (name, CD) in (("GEO", GEO_units()), ("SI", SI_units()))
    nd(x, u) = nondimensionalize(x * u, CD)
    dim(y, u) = ustrip(dimensionalize(y, u, CD))

    for row in read_golden("GrainBoundarySliding.csv")
        (; n, p) = row
        law = nondimensionalize(
            GrainBoundarySliding(;
                n, p, A = row.A * Pa^(-n) * m^(-p) / s, E = row.E * J / mol, V = row.V * m^3 / mol,
                R = row.R * J / mol / K, d = row.d * m, Apparatus = Int(row.apparatus)
            ), CD
        )
        args = (; T = nd(row.T, K), P = nd(row.P, Pa))    # the grain size is the stored one
        @test dim(compute_εII(law, nd(row.tau, Pa); args...), s^-1) ≈ row.eps_of_tau rtol = RTOL
        @test dim(compute_τII(law, nd(row.eps, s^-1); args...), Pa) ≈ row.tau_of_eps rtol = RTOL
    end

    for row in read_golden("Peierls.csv")
        (; n, q, o) = row
        fields = (;
            n, q, o, TauP = row.TauP * Pa, E = row.E * J / mol, R = row.R * J / mol / K,
            Apparatus = Int(row.apparatus),
        )
        T = nd(row.T, K)
        if row.law == 1
            law = nondimensionalize(PeierlsCreep(; fields..., A = row.A / s), CD)
            @test close_to(dim(compute_τII(law, nd(row.eps, s^-1); T), Pa), row.tau_of_eps, row.TauP)
        else
            law = nondimensionalize(NonLinearPeierlsCreep(; fields..., A = row.A * Pa^(-n) / s), CD)
        end
        @test dim(compute_εII(law, nd(row.tau, Pa); T), s^-1) ≈ row.eps_of_tau rtol = RTOL
    end

    for row in read_golden("VolumeBoundaryDiffusion.csv")
        law = nondimensionalize(
            VolumeBoundaryDiffusionCreep(;
                D0v = row.D0v * m^2 / s, Qv = row.Qv * J / mol, D0b = row.D0b * m^2 / s, Qb = row.Qb * J / mol,
                δ = row.delta * m, Vm = row.Vm * m^3 / mol, R = row.R * J / mol / K, d = row.d * m,
                Apparatus = Int(row.apparatus)
            ), CD
        )
        T = nd(row.T, K)
        @test dim(compute_εII(law, nd(row.tau, Pa); T), s^-1) ≈ row.eps_of_tau rtol = RTOL
        @test dim(compute_τII(law, nd(row.eps, s^-1); T), Pa) ≈ row.tau_of_eps rtol = RTOL
    end
end
