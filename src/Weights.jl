module Weights

using ..Data

import DimensionalData as DD
import LinearAlgebra: Diagonal
import Statistics as stats
import StatsBase.ecdf

using Dates
using DimensionalData: Dim, @d, dims, hasdim, dimnum, otherdims
using Distributions
using FillArrays
using JLD2
using NCDatasets
using Serialization
using Setfield: @set
using Turing
using YAXArrays




@kwdef struct ConfigWeights
    performance::Dict{String,Float64} = Dict()
    independence::Dict{String,Float64} = Dict()
    sigma_performance::Float64 = 0.5
    sigma_independence::Float64 = 0.5
end

@kwdef struct MMEWeights
    w::YAXArray
    name::String

    function MMEWeights(w::YAXArray, name::String)
        Data.throwErrorIfDimMissing(w, :model)
        # the weight array must only have dimension :model
        if length(dims(w)) != 1
            throw(ArgumentError("MMEWEights array must only have dimension :model!"))
        end
        if isempty(name)
            @warn "MMEWeights wasn't assigned a name!"
        end
        return new(w, name)
    end
end

"""
    MMEWeights(weights::YAXArray, ids::Vector{String}, name::String)

Combine weights given in `weights` at `ids` into a normalized MMEWeight.

# Arguments:

  - `weights::YAXArray`: Must have dimensions :weight and :model.
  - `ids::Vector{String}`: weights in `weights` where dimension :weights equals these ids will be combined.
  - `name::String`: Name of the new MMEWeights-instance.
"""
function MMEWeights(weights::YAXArray, ids::Vector{String}, name::String)
    Data.throwErrorIfDimMissing(weights, [:model, :weight])

    models = collect(lookup(weights, :model))
    wP = YAXArray((Dim{:model}(models),), ones(length(models)))
    for id in ids
        wP = @d wP .* weights[weight=At(id)]
    end
    wP = wP ./ sum(wP)
    return MMEWeights(w = wP, name = name)
end



@kwdef struct ClimWIP
    performance_distances::Dict # from diagnostics to performance distances for all members
    independence_distances::Dict # from diagnostics to independence distances for all members
    Di::YAXArray # generalized distances each model wrt performance
    Sij::YAXArray # generalized distances between pairs of models
    w::YAXArray # contains all three types of normalized weights (wI, wP, combined)
    config::ConfigWeights # metadata
end


function Base.show(io::IO, x::ClimWIP)
    println(io, "::$(typeof(x)):")
    println(io, "weights: $(Array(x.w.weight))")
    println(io, "#models: $(length(x.w.model))")
end

include("weights-utils.jl")

end
