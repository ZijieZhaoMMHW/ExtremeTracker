for name in ("atlantic", "pacific", "volume", "australia")
    include(joinpath(@__DIR__, "..", "examples", "example_$name.jl"))
end
case_fixture(name) = matread(joinpath(@__DIR__, "fixtures", "case_$name.mat"))

@testset "ECCO ocean neighborhoods" begin
    a = example_atlantic()
    ref = case_fixture("atlantic")
    @test all(a.neighbors[i] == vecmat(ref["neighbors"][i]) for i in eachindex(a.neighbors))
    @test isequal(a.box, ref["box"])
    @test isequal(a.near, ref["near"])
    @test a.changed == ref["changed"]
    @test count(a.changed[a.ix,a.iy]) == 18
end

@testset "Pacific regional identities" begin
    p = example_pacific()
    ref = case_fixture("pacific")
    @test count(p.mask) == 199131
    @test p.audit == ref["audit"]
    test_overlap_exact(p.overlap, overlap_from_mat(ref["overlap"]))
    test_indexed_exact(p.axial, indexed_from_mat(ref["axial"], 3))
    test_indexed_exact(p.direct, indexed_from_mat(ref["direct"], 3))
    @test partition_equal(p.axial, p.direct)
    @test length(p.overlap) == 19 && length(p.direct) == 6
end

@testset "Multiple independent 4-D events" begin
    for (name, n, voxels) in (("dateline", 3, 9937), ("llc", 4, 3057))
        v = example_volume(name)
        ref = case_fixture(name)
        test_indexed_exact(v.tracks, indexed_from_mat(ref["tracks"], length(v.dims)))
        @test v.predicted == vec(ref["predicted"])
        @test v.before == 5
        @test v.info.n_tracks == n
        @test sum(sum(t.nvoxels) for t in v.tracks) == length(v.idx) == voxels
        @test all(issorted(t.day) && length(t.day) == length(t.indices) for t in v.tracks)
    end
end

@testset "ERA5 air-temperature example" begin
    a = example_australia()
    ref = case_fixture("australia")
    test_indexed_exact(a.replay, indexed_from_mat(ref["replay"], 3))
    @test a.peak == ref["peak"] == 4
    @test isapprox(a.score, vec(ref["score"]); rtol=1e-12)
    @test isapprox(a.r, ref["r"]; rtol=1e-12)
    @test float_match(a.daily, ref["daily"])
    @test float_match(a.stages, ref["stages"])
    @test float_match(a.x, ref["x"]; atol=2e-15)
    @test float_match(a.y, ref["y"]; atol=2e-15)
    println("ERA5 maximum absolute errors (K), daily and stage fields ",
            maximum(abs.(a.daily .- ref["daily"])), " ", maximum(abs.(a.stages .- ref["stages"])))
end
