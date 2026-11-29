import ModelWeights.Data as mwd
import ModelWeights.Weights as mww

using DimensionalData: Dim, At
using Test
using YAXArrays: YAXArray

# basic data with matching dimensions
const data = YAXArray(
    (Dim{:model}(["ESM1", "ESM2"]),),
    [12, 10],
)

const data2d = YAXArray(
    (
        Dim{:time}([1850, 1950]),
        Dim{:member}(["ESM1#r1i1p1f1", "ESM2#r1i1p1f1", "ESM2#r1i1p1f2"]),
    ),
    [10 20 40; 5 10 20],
)

const mat2d = [10 20 40; 5 10 20]

const weights = YAXArray(
    (Dim{:model}(["ESM1", "ESM2"]),),
    [7.5, 2.5],
)

const weights1 = YAXArray(
    (Dim{:model}(["ESM1", "ESM2"]),),
    [0.75, 0.25],
)

weights_members2d = YAXArray(
    (
        Dim{:weight}(["wP1", "wP2"]),
        Dim{:member}(["ESM1#r1i1p1f1", "ESM2#r1i1p1f1", "ESM2#r1i1p1f2"]),
    ),
    [0.2 0.7 0.1; 0.6 0.3 0.1],
)
weights_members1d = YAXArray(
    (
        (Dim{:member}(["ESM1#r1i1p1f1", "ESM2#r1i1p1f1", "ESM2#r1i1p1f2"])),
    ),
    [0.1, 0.5, 0.4],
)

w_members1d = [0.1, 0.5, 0.4]

weights_models = YAXArray(
    (Dim{:weight}(["wP1", "wP2"]), Dim{:model}(["ESM1", "ESM2"])),
    [0.2 0.8; 0.6 0.4],
)


@testset "Test alignWeightsAndData" begin
    weights_models = YAXArray(
        (Dim{:model}(["ESM1", "ESM2", "ESM3"]),),
        [1/5, 3/5, 1/5],
    )
    weights_members = YAXArray(
        (Dim{:member}(["ESM1#r1", "ESM2#r1", "ESM2#r2", "ESM3#r1"]),),
        [1/5, 2/5, 1/5, 1/5],
    )
    df_members = YAXArray(
        (Dim{:member}(["ESM1#r1", "ESM1#r2", "ESM2#r1"]),),
        [10, 20, 30],
    )
    df_models = YAXArray(
        (Dim{:model}(["ESM1", "ESM2", "ESM3"]))
    )
    # level data: :member, level weights: :model; more weights than models in data
    w, d = mwd.alignWeightsAndData(df_members, weights_models)
    @test all(isapprox.(Array(w), [0.25, 0.75]))
    # level data: :model, level weights: :member; # This case should be avoided, because it is not clear that the
    # weights for one model were computed based on the same members as the models in data were.
    w, d = mwd.alignWeightsAndData(df_models, weights_members)
    @test all(isapprox.(Array(w), [1/5, 3/5, 1/5]))
    # weights and data on level of models
    w, d = mwd.alignWeightsAndData(df_models, weights_models)
    @test Array(w) == Array(weights_models)
    # weights and data on level of members; members are not identical
    w, d = mwd.alignWeightsAndData(df_members, weights_members)
    @test all(isapprox.(Array(w), [1/3, 2/3]))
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
    data = YAXArray(
        (Dim{:member}(members), Dim{:time}(["Jan", "Feb"])),
        reshape(vals, 4, 2),
        meta,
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
    ws = mww.weightedSum(data, weights)
    @test ws == 7.5 * 12 + 2.5 * 10
    @test isa(ws, Number)
    wa = mww.weightedAvg(data; weights)
    @test wa == 0.75 * 12 + 0.25 * 10
    @test isa(wa, Number)

    # with YAXArrays with multiple dimensions
    ws = mww.weightedSum(data2, weights_members1d .* 10)
    @test all(isapprox.(ws.data, [270, 135])) #[10 100 160; 5 50 80]
    wa = mww.weightedAvg(data2, weights_members1d)
    @test all(isapprox.(wa.data, [27, 13.5])) #[1+10+16; 0.5+5+8]


    # with simple arrays
    ws = mww.weightedSum(mat2d, w_members1d .* 10)
    @test all(isapprox.(ws, [270, 135])) #[10 100 160; 5 50 80]
    wa = mww.weightedAvg(mat2d, w_members1d)
    @test all(isapprox.(wa, [27, 13.5])) #[1+10+16; 0.5+5+8]
end

@testset "Test equalWeights" begin
    members = [
        "ACCESS-CM2#r10i1p1f1_gn",
        "CNRM-CM6-1#r13i1p1f2_gr",
        "CNRM-CM6-1#r15i1p1f2_gr",
        "MIROC6#r23i1p1f1_gn",
    ]
    vals = [1, 2, 3, 4, 5.5, 6.5, 7.5, 8.5]
    data =
        YAXArray((Dim{:member}(members), Dim{:time}(["Jan", "Feb"])), reshape(vals, 4, 2))
    w1 = mww.equalWeights(data; use_members = true)
    @test Array(w1) == [1/3, 1/6, 1/6, 1/3]
    w2 = mww.equalWeights(data; use_members = false)
    @test Array(w2) == [1/4, 1/4, 1/4, 1/4]

    models = ["ACCESS-CM2", "CNRM-CM6-1", "MIROC6"]
    vals = [1, 2, 3, 4, 5, 6]
    data = YAXArray((Dim{:model}(models), Dim{:time}(["Jan", "Feb"])), reshape(vals, 3, 2))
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
    w = YAXArray((Dim{:model}(models),), [0.1, 0.5, 0.4])
    w_members = mww.distributeWeightsAcrossMembers(w, members)
    @test w_members == [0.1, 0.25, 0.25, 0.4]
end

@testset "Test saveWeightsAsNCFile" begin end


@testset "Test applyWeights" begin end
