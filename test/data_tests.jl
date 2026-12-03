import ModelWeights.Data as mwd
import DimensionalData as DD

using Dates
using DimensionalData: Dim, dims, At
using Test
using YAXArrays


function yax(arr; properties = Dict{String,Any}(), dimensions...)
    dims_tuple = map(
        (name, vals) -> Dim{name}(vals),
        Tuple(keys(dimensions)),
        Tuple(values(dimensions)),
    )
    # the following reshapes the input data to match the given dimensions, the length of
    # the input data must equal the sum of all dimensions.
    shape = map(length, dims_tuple)
    if ndims(arr) == 1 && length(shape) > 1
        length(arr) != prod(shape) &&
            throw(DimensionMismatch("input data cannot be reshaped to given dimensions."))
        arr = reshape(arr, shape)
    end
    return YAXArray(dims_tuple, arr, properties)
end


function setupDataPaths()
    paths_lgm_tas = joinpath.(
        @__DIR__,
        ["data/lgm-cmip5-tas-climatologies", "data/lgm-cmip6-tas-climatologies"],
    )
    paths_lgm_tos = joinpath.(
        @__DIR__,
        ["data/lgm-cmip5-tos-climatologies", "data/lgm-cmip6-tos-climatologies"],
    )
    paths_lgm_tas = joinpath.(@__DIR__, paths_lgm_tas)
    paths_lgm_tos = joinpath.(@__DIR__, paths_lgm_tos)
    return Dict("lgm-tas" => paths_lgm_tas, "lgm-tos" => paths_lgm_tos)
end


@testset "Test joinDataMaps" begin
    yax1 = yax(
        reshape(vcat([1 2], [3 4], [5 6]), 2, 3, 1);
        row = ["r1", "r2"],
        column = ["c1", "c2", "c3"],
        stack = ["s1"],
    )
    yax2 = yax(
        reshape(1:6, 2, 3, 1);
        row = ["r1", "r2"],
        column = ["c1", "c2", "c3"],
        stack = ["s1"],
    )
    dm1 = mwd.DataMap(Dict("id1" => yax1))
    dm2 = mwd.DataMap(Dict("id2" => yax2))
    @test mwd.joinDataMaps(dm1, dm2) == mwd.DataMap(Dict("id1" => yax1, "id2" => yax2))
    # warning is thrown and value of shared key is taken from the second argument
    @test (@test_logs (:warn,) mwd.joinDataMaps(
        dm1,
        mwd.DataMap(Dict("id1" => yax2));
        warn_msg = "my warning",
    )) == mwd.DataMap(Dict("id1" => yax2))
end

@testset "Test metaDataFromESMValToolRecipes" begin end

@testset "Test metaDataFromYAML" begin end

@testset "Test resolvePathsFromMetaData" begin end


@testset "Test loadDataFromYAML" begin
    # path = "/albedo/home/brgrus001/ModelWeightsPaper/work/configs/climwip/climwip-model-data.yml"
    # data = mwd.loadDataFromYAML(path, preview = true);
end


@testset "Test getAtModel" begin
    a = [1 2 3]
    b = [4 5 6]
    da = YAXArray((Dim{:model}(["m1", "m2"]), Dim{:var}(["tas", "tos", "pr"])), vcat(a, b))
    @test mwd.getAtModel(da, "m1") == [1, 2, 3]

    mwd.putAtModel!(da, "m2", [17, 2, 1987])
    @test mwd.getAtModel(da, "m2") == [17, 2, 1987]
end

# TODO: The following testset retrieves local data, update this to use on-the-fly generated pseudo data.
# @testset "Test defineDataMap(path::String, id::String) filename_format :cmip" begin
#     # Original (from ESGF) CMIP data, may include the timerange or not, for both cmip5 and cmip6.

#     # directory contains pr and tas data for CCSM4 model. The distinguishing variable is not model, but variable...
#     # TODO: this is not supported! (does run, but loads metadata for both variables, but just the first variable's data)
#     path_cmip5 = "/albedo/work/projects/p_pool_clim_data/cmip5/output1/NCAR/CCSM4/midHolocene/mon/atmos/Amon/r1i1p1/v20120604";

#     for fn in [:cmip, :cmip5]
#         df = mwd.defineDataMap(
#             path_cmip5,
#             "midHolocene";
#             filename_format = :cmip,
#             constraint = Dict(:variables => ["tas"])
#         )
#         @test Array(df["midHolocene"].member) == ["CCSM4#r1i1p1"]
#         @test df["midHolocene"].properties["name"] == ["tas"]
#     end

#     # do not constrain variables:
#     df = mwd.defineDataMap(
#         path_cmip5,
#         "midHolocene";
#         filename_format = :cmip
#     )
#     # since the directory contains multiple variables for the same model, it should return all data,
#     # and model CCSM4 should be twice in the model dimension. TODO: this is not supported yet
#     @test_broken length(dims(df["midHolocene"], :member)) == 2
#     @warn "The directory should contain data for one variable and multiple models, or just one model and variable for multiple time periods, but not multiple variables for one model."

#     # CMIP6
#     # directory only contains orog_fx_AWI-ESM-1-REcoM_historical_r1i1p1f1_gn.nc
#     path_cmip6 = "/albedo/work/projects/p_pool_clim_data/CMIP6/CMIP/AWI/AWI-ESM-1-REcoM/historical/r1i1p1f1/fx/orog/gn/v20230314/"
#     for fn in [:cmip, :cmip6]
#         df = mwd.defineDataMap(
#             path_cmip6,
#             "orog-historical";
#             filename_format = fn
#         )
#         @test Array(df["orog-historical"].member) == ["AWI-ESM-1-REcoM#r1i1p1f1"]
#     end
#     # directory contains multiple files with pr for AWI-ESM-1-REcoM, for various time periods, from 1850-2014
#     path_cmip6 = "/albedo/work/projects/p_pool_clim_data/CMIP6/CMIP/AWI/AWI-ESM-1-REcoM/historical/r1i1p1f1/Amon/pr/gn/v20230314"
#     for fn in [:cmip, :cmip6_tr]
#         df = mwd.defineDataMap(
#             path_cmip6,
#             "pr-historical-ts";
#             filename_format = fn
#         )
#         @test year(df["pr-historical-ts"].time[1]) == 1850
#         @test year(df["pr-historical-ts"].time[end]) == 2014
#     end
# end

# Needs to be updated:
# @testset "Test defineDataMap" begin
#     filename_format = :esmvaltool
#     dtype = "cmip"
#     data_paths = setupDataPaths()

#     paths_lgm = [data_paths["lgm-tas"], data_paths["lgm-tos"]]
#     ids = ["lgm-tas-data", "tos_lgm"]
#     data = mwd.defineDataMap(paths_lgm, ids; dtype, filename_format)
#     @test size(data["lgm-tas-data"]) == (72, 36, 17)
#     @test size(data["tos_lgm"]) == (72, 36, 16)

#     constraint = Dict{String, Union{Vector{String}, Symbol}}("level_shared" => :member)
#     data = mwd.defineDataMap(paths_lgm, ids; dtype, filename_format, constraint)
#     @test data["lgm-tas-data"].member == data["tos_lgm"].member
#     @test length(data["lgm-tas-data"].member) == 15

#     constraint["models"] = ["GISS-E2-R"]
#     data = mwd.defineDataMap(paths_lgm, ids; dtype, filename_format, constraint)
#     @test length(data["lgm-tas-data"].member) == 2

#     constraint["models"] = ["GISS-E2-R#r1i1p150"]
#     data = mwd.defineDataMap(paths_lgm, ids; dtype, filename_format, constraint)
#     @test length(data["lgm-tas-data"].member) == 1
# end


@testset "Test group and groupReduce" begin
    val(x) = only(Array(x)) # value of a 0-dimensional selection
    times = [Dates.DateTime(y, m) for y = 2000:2002 for m = 1:12]
    models = ["ESM1", "ESM2"]
    vals = Array{Union{Missing,Float64}}(reshape(Float64.(1:(36*2)), 36, 2))
    vals[1, 2] = missing # January 2000 of ESM2
    ts = yax(vals; properties = Dict("units" => "km2"), time = times, model = models)

    g = mwd.group(ts, :time, Dates.month)
    @test g.keys == collect(1:12)
    @test g.new_dim == :month
    @test all(length.(g.indices) .== 3)
    @test g.indices[1] == [1, 13, 25]
    @test size(g[2]) == (3, 2)

    m = mwd.groupReduce(g, mwd.meanSkipMissing)
    @test collect(DD.name.(dims(m))) == [:month, :model]
    @test collect(dims(m, :month)) == collect(1:12)
    @test collect(dims(m, :model)) == models
    @test val(m[month=At(1), model=At("ESM1")]) ≈ (1 + 13 + 25) / 3
    @test val(m[month=At(1), model=At("ESM2")]) ≈ (49 + 61) / 2 # missing skipped
    @test val(m[month=At(12), model=At("ESM2")]) ≈ (48 + 60 + 72) / 3
    @test m.properties["units"] == "km2"
    @test !any(ismissing, m)

    # reusing the grouping with another function
    mx = mwd.groupReduce(g, maximum)
    @test val(mx[month=At(3), model=At("ESM1")]) == 27
    @test ismissing(val(mwd.groupReduce(g, sum)[month=At(1), model=At("ESM2")]))

    # shortcut, grouped dimension not first, anonymous key function
    ts_t = YAXArray((Dim{:model}(models), Dim{:time}(times)), permutedims(vals))
    y = mwd.groupReduce(ts_t, Dates.year, mwd.meanSkipMissing)
    @test collect(DD.name.(dims(y))) == [:model, :year]
    @test val(y[model=At("ESM1"), year=At(2001)]) ≈ sum(13:24) / 12
    q = mwd.groupReduce(ts_t, t -> Dates.quarterofyear(t), maximum; new_dim = :quarter)
    @test collect(dims(q, :quarter)) == [1, 2, 3, 4]

    # one-dimensional data
    v = mwd.groupReduce(ts[model=At("ESM1")], Dates.month, mwd.meanSkipMissing)
    @test size(v) == (12,)
    @test val(v[month=At(2)]) ≈ (2 + 14 + 26) / 3

    @test_throws ArgumentError mwd.group(ts, :date, Dates.month)
    @test ismissing(mwd.meanSkipMissing([missing, missing]))
end
