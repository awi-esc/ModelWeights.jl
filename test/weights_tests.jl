import ModelWeights.Data as mwd
import ModelWeights.Weights as mww

using DimensionalData: Dim, At, dims
using Test
using YAXArrays: YAXArray


const MODELS = ["ESM1", "ESM2", "ESM3"]
const MEMBERS = ["ESM1#r1i1p1f1", "ESM2#r1i1p1f1", "ESM2#r1i1p1f2", "ESM3#r1i1p1f1"]

"""
    create_data(values; properties = Dict{String,Any}(), dims...)

Build a YAXArray from `values`. Each keyword in `dims` names one dimension in
order, e.g. `model = ["ESM1", "ESM2"]`.
"""
function create_data(values::AbstractArray; properties = Dict{String,Any}(), dims...)
    yax_dims = Tuple(Dim{name}(collect(lookup)) for (name, lookup) in pairs(dims))
    return YAXArray(yax_dims, values, properties)
end

data1d_models = create_data([12, 8, 8]; model = MODELS)
data1d_members = create_data([12, 10, 6, 8]; member = MEMBERS)

data2d_models = create_data([10 30 60; 5 15 30]; time = [1850, 1950], model = MODELS)
data2d_members =
    create_data([10 20 40 60; 5 10 20 30]; time = [1850, 1950], member = MEMBERS)

w_models = create_data([0.25, 0.25, 0.5]; model = MODELS)
w_members = create_data([0.25, 0.125, 0.125, 0.5]; member = MEMBERS)
#w_models_2d = create_data([0.25 0.25 0.5; 0 0.5 0.5]; weight = ["wP1", "wp2"], model = MODELS)
#w_members_2d = create_data([0.25 0.125 0.125 0.5; 0 0.25 0.25 0.5]; weight = ["wP1", "wP2"], member = MEMBERS)


@testset "Test alignWeightsAndData basics" begin
    # basic cases, nothing changes same level, identical dimensions
    w, d = mwd.alignWeightsAndData(data1d_members, w_members)
    @test w == w_members
    @test d == data1d_members
    w, d = mwd.alignWeightsAndData(data1d_models, w_models)
    @test w == w_models
    @test d == data1d_models

    # level data: :member, level weights: :model
    w, d = mwd.alignWeightsAndData(data1d_members, w_models)
    @test w == w_models # weights unchanged
    @test Array(d) == Array(data1d_models) # data is summarized
    @test dims(d, :model) == dims(data1d_models, :model)
    # level data: :model, level weights: :member
    w, d = mwd.alignWeightsAndData(data1d_models, w_members)
    @test w == w_models # weights summed up within members
    @test dims(w, :model) == dims(d, :model) # level of weights changed to :model
    @test Array(d) == Array(data1d_models) # data unchanged
end

@testset "Test alignWeightsAndData" begin
    # data and weights are not defined on exactly the same models/members
    weights_models = create_data([1/5, 3/5, 1/5]; model = ["ESM1", "ESM2", "ESM3"])
    weights_members = create_data(
        [1/5, 2/5, 1/5, 1/5];
        member = ["ESM1#r1", "ESM2#r1", "ESM2#r2", "ESM3#r1"],
    )

    df_members = create_data([10, 20, 30]; member = ["ESM1#r1", "ESM1#r2", "ESM2#r1"])
    #weights include more models than data; data: member, weights: :model
    w, d = @test_logs (
        :warn,
        r"Weights were renormalized since data of models missing for which weights have been computed:",
    ) match_mode = :any mwd.alignWeightsAndData(df_members, weights_models)
    @test all(isapprox.(Array(w), [0.25, 0.75]))
    @test all(isapprox.(Array(d), [15, 30]))
    @test dims(d, :model) == dims(w, :model)
    @test Array(dims(d, :model)) == ["ESM1", "ESM2"]

    df_models = create_data([4, 5, 6]; model = ["ESM1", "ESM2", "ESM3"])

    # level data: :model, level weights: :member; # This case should be avoided, because it is not clear that the
    # weights for one model were computed based on the same members as the models in data were.
    w, d = @test_logs (:warn, r"") match_mode = :any mwd.alignWeightsAndData(
        df_models,
        weights_members,
    )
    @test all(isapprox.(Array(w), [1/5, 3/5, 1/5])) # weights are summed up
    @test dims(w, :model) == dims(d, :model)
    @test dims(w, :model) == dims(df_models, :model)
    @test d == df_models # data does not change

    # weights and data on level of members; members are not identical
    w, d =
        @test_logs (:warn, r"No weights were computed") match_mode = :any mwd.alignWeightsAndData(
            df_members,
            weights_members,
        )
    @test all(isapprox.(Array(w), [1/3, 2/3])) # [1/5 2/5] normalized
end

@testset "Test distancesData" begin end

@testset "Test distancesModels" begin end

@testset "Test generalizedDistances" begin end

@testset "Test uncertaintyRanges" begin end

@testset "Test climwipWeights" begin end

@testset "Test areaWeightedRMSE" begin end


@testset "Test summarizeMembers vectors" begin
    members = [
        "ACCESS-CM2#r10i1p1f1_gn",
        "CNRM-CM6-1#r13i1p1f2_gr",
        "CNRM-CM6-1#r15i1p1f2_gr",
        "MIROC6#r23i1p1f1_gn",
    ]
    vals = [1, 2, 3, 4, 5.5, 6.5, 7.5, 8.5]
    meta = Dict(
        "id" => [
            "ACCESS-CM2",
            "CNRM-CM6-1#r13i1p1f2_gr",
            "CNRM-CM6-1#r15i1p1f2_gr",
            "MIROC6",
        ],
        "variable" => ["tas", "tas", "tas", "tas"],
        "info" => Dict("any-key" => "any-value"),
    )
    data = create_data(
        reshape(vals, 4, 2);
        properties = meta,
        member = members,
        time = ["Jan", "Feb"],
    )
    averaged = mwd.summarizeMembers(data)
    @test Array(averaged[model=At("CNRM-CM6-1")]) == [2.5, 7.0]
    @test length(averaged.model) == 3
    # test if metadata also has the correct size
    @test length(averaged.properties["id"]) == 3
    @test length(averaged.properties["id"][2]) == 2
    @test length(averaged.properties["variable"]) == 3

    info = get(averaged.properties, "info", nothing)
    @test !isnothing(info) && !isempty(info)
end

@testset "Test summarizeMembers matrices" begin end

@testset "Test weightedSum and weightedAvg" begin
    # with YAXArrays with single dimension
    ws = mww.weightedSum(data1d_models, w_models)
    @test ws == 1/4 * 12 + 1/4 * 8 + 1/2 * 8
    @test isa(ws, Number)
    wa = mww.weightedAvg(data1d_models; weights = w_models)
    @test wa == 1/4 * 12 + 1/4 * 8 + 1/2 * 8
    @test isa(wa, Number)

    # with YAXArrays with multiple dimensions in data
    ws = mww.weightedSum(data2d_models, w_models .* 10)
    @test all(isapprox.(ws.data, [400, 200])) #[25 75 300; 12.5 37.5 150]
    wa1 = mww.weightedAvg(data2d_models, w_models)
    wa2 = mww.weightedAvg(data2d_models, w_models .* 10)
    @test wa1 == wa2
    @test all(isapprox.(wa1.data, [40, 20]))

    # with simple arrays
    ws = mww.weightedSum(Array(data2d_members), Array(w_members) .* 10)
    @test all(isapprox.(ws, [400, 200])) #[10 50 100 240; 5 25 50 120]
    wa = mww.weightedAvg(Array(data2d_members), w_members)
    @test all(isapprox.(wa, [40, 20]))
end

@testset "Test equalWeights" begin
    members = [
        "ACCESS-CM2#r10i1p1f1_gn",
        "CNRM-CM6-1#r13i1p1f2_gr",
        "CNRM-CM6-1#r15i1p1f2_gr",
        "MIROC6#r23i1p1f1_gn",
    ]
    vals = [1, 2, 3, 4, 5.5, 6.5, 7.5, 8.5]
    data = create_data(reshape(vals, 4, 2); member = members, time = ["Jan", "Feb"])
    w1 = mww.equalWeights(data; use_members = true)
    @test Array(w1) == [1/3, 1/6, 1/6, 1/3]
    w2 = mww.equalWeights(data; use_members = false)
    @test Array(w2) == [1/4, 1/4, 1/4, 1/4]

    models = ["ACCESS-CM2", "CNRM-CM6-1", "MIROC6"]
    vals = [1, 2, 3, 4, 5, 6]
    data = create_data(reshape(vals, 3, 2); model = models, time = ["Jan", "Feb"])
    w = mww.equalWeights(data)
    @test Array(w) == [1/3, 1/3, 1/3]
end

@testset "Test distributeWeightsAcrossMembers" begin
    models = ["ACCESS-CM2", "CNRM-CM6-1", "MIROC6"]
    members = [
        "ACCESS-CM2#r10i1p1f1_gn",
        "CNRM-CM6-1#r13i1p1f2_gr",
        "CNRM-CM6-1#r15i1p1f2_gr",
        "MIROC6#r23i1p1f1_gn",
    ]
    w = create_data([0.1, 0.5, 0.4]; model = models)
    w_members = mww.distributeWeightsAcrossMembers(w, members)
    @test w_members == [0.1, 0.25, 0.25, 0.4]
end

@testset "Test saveWeightsAsNCFile" begin end


@testset "Test applyWeights" begin end
