include("densityFn.jl")

using Test

@testset "Physical stability mask" begin

    # Buoyant system and dense restite
    @test get_physical_mask(0.1, 3200, 3500, 3300) == 1.0

    # Dense system below extraction threshold
    @test isnan(get_physical_mask(0.1, 3400, 3500, 3300))

    # Dense system above extraction threshold
    @test get_physical_mask(0.3, 3400, 3500, 3300) == 1.0

    # Buoyant restite
    @test isnan(get_physical_mask(0.3, 3200, 3100, 3300))

    # Melt fraction boundaries
    @test isnan(get_physical_mask(0.0, 3200, 3500, 3300))
    @test isnan(get_physical_mask(0.2, 3400, 3500, 3300))
    @test get_physical_mask(0.6, 3400, 3500, 3300) == 1.0
    @test isnan(get_physical_mask(0.61, 3200, 3500, 3300))

    # Invalid density
    @test isnan(get_physical_mask(0.1, 0.0, 3500, 3300))

    # Neutral restite buoyancy
    @test isnan(get_physical_mask(0.3, 3200, 3300, 3300))

end


@testset "TTG compositional mask" begin

    # Valid TTG
    @test get_TTG_mask([67.0, 4.5, 1.5]) == 1.0

    # Insufficient silica
    @test isnan(get_TTG_mask([63.0, 4.5, 1.5]))

    # Insufficient sodium
    @test isnan(get_TTG_mask([67.0, 3.5, 1.5]))

    # Excessive potassium
    @test isnan(get_TTG_mask([67.0, 4.5, 4.0]))

    # Exact compositional boundaries
    @test isnan(get_TTG_mask([64.0, 4.5, 1.5]))
    @test isnan(get_TTG_mask([67.0, 4.0, 1.5]))
    @test isnan(get_TTG_mask([67.0, 5.0, 4.0]))

    # Invalid units
    @test_throws ArgumentError get_TTG_mask([0.67, 0.045, 0.015])

    # Invalid model output
    @test isnan(get_TTG_mask([NaN, NaN, NaN]))

    # Different oxide ordering
    @test get_TTG_mask([1.5, 67.0, 4.5]; ox_list = ["K2O", "SiO2", "Na2O"]) == 1.0

end