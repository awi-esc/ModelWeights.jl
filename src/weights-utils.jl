"""
    weightedSum(data::YAXArray, weights::YAXArray)

Compute the weighted sum of `data` across its `:model` or `:member` dimension, weighted by
`weights`, for every combination of the remaining dimensions.

If `data` has no other dimension than `:model` or `:member`, a scalar is returned.

# Arguments:

  - `data::YAXArray`: must have dimension `:model` or `:member`.
  - `weights::YAXArray`: weights for models or individual members, must have a single
    dimension `:model` or `:member`.
"""
function weightedSum(data::YAXArray, weights::YAXArray)
    model_dim = Data.modelDim(data)
    # there can be more weights than data, even though levels are aligned
    if !hasdim(weights, model_dim) || lookup(weights, model_dim) != lookup(data, model_dim)
        weights, data = Data.alignWeightsAndData(data, weights)
    end
    dim = dimnum(data, model_dim)
    weighted_sum = weightedSum(Array(data), weights.data; dim)
    remaining_dims = otherdims(data, model_dim)
    return isempty(remaining_dims) ? Data._zeroDimToScalar(weighted_sum) :
           YAXArray(remaining_dims, weighted_sum)
end



"""
    weightedSum(data::AbstractArray, weights::AbstractArray; dim::Int = ndims(data))

Compute the weighted sum of `data` along dimension `dims`, where `length(weights) == size(data, dims)`.

The summed dimension is dropped.

# Keywords

  - `dim::Int=ndims(data)`: dimension along which weighted sum is computed, default: last dim
"""
function weightedSum(data::AbstractArray, weights::AbstractArray; dim::Int = ndims(data))
    if size(data, dim) != length(weights)
        throw(
            DimensionMismatch(
                "size(data, $dim) = $(size(data, dim)) but length(weights) = $(length(weights))",
            ),
        )
    end
    # broadcasting is done by matching positions, e.g. data=3x4 and weights=4 would fail
    # we need weights=1x4 to make it work
    shape_w = ntuple(i -> i == dim ? length(weights) : 1, ndims(data))
    w = reshape(weights, shape_w)
    return dropdims(sum(data .* w; dims = dim); dims = dim)
end

"""
    weightedAvg(
        data::YAXArray;
        weights::Union{YAXArray,Nothing} = nothing,
        use_members_equal_weights::Bool = true
    )

Compute the weighted average values of `data` across its `:model` or `:member` dimension,
weighted by `weights`, for every combination of the remaining dimensions.

If `data` has no other dimension than `:model` or `:member`, a scalar is returned. If no
weight vector is provided, unweighted average is computed.

# Arguments:

  - `data::YAXArray`: must have dimension `:model` or `:member`
  - `weights::Union{YAXArray,Nothing} = nothing`: weights for models or individual members,
    must have a single dimension :model or :member
  - `use_members_equal_weights::Bool`:  if `weights` is nothing, all models receive equal
    weight. Then, if `use_members_equal_weights` is true, the number of members per model is
    taken into account, e.g. ["m1#run1", "m1#run2", "m1#run3", "m2#run1"] yields
    [1/4, 1/4, 1/4, 1/4] if `use_members_equal_weights = false` and if
    `use_members_equal_weights = true`,
    [1/2 * 1/3, 1/2 * 1/3, 1/2 * 1/3, 1/2] = [1/6, 1/6, 1/6, 1/2].
"""
function weightedAvg(
    data::YAXArray;
    weights::Union{YAXArray,Nothing} = nothing,
    use_members_equal_weights::Bool = true,
)
    model_dim = Data.modelDim(data)
    equal_weighting = isnothing(weights)
    if equal_weighting
        weights = equalWeights(data; use_members = use_members_equal_weights)
    else
        # make sure that weights sum up to one
        weights = weights ./ Data.add(weights, model_dim)
    end
    return weightedSum(data, weights)
end

function weightedAvg(
    data::YAXArray,
    weights::YAXArray;
    use_members_equal_weights::Bool = true,
)
    return weightedAvg(data; weights, use_members_equal_weights)
end

"""
    weightedAvg(data::AbstractArray, weights::AbstractVector)

Compute weighted average across last dimension of `data` using `weights`.
"""
function weightedAvg(data::AbstractArray, weights::AbstractVector)
    return weightedAvg(data, weights, length(size(data)))
end


"""
    weightedAvg(data::AbstractArray, weights::AbstractVector, idx_dim::Int)

Compute the weighted average of `data` along dimension `idx_dim` using `weights`.

Note that `weights` are rescaled to sum to 1 and dimension `idx_dim` is dropped.
"""
function weightedAvg(data::AbstractArray, weights::AbstractVector, idx_dim::Int)
    return weightedSum(data, weights ./ sum(weights); dim = idx_dim)
end


"""
    weightedVar(data::YAXArray, w::AbstractVector; correct::Bool = false)

Compute the weighted variance of `data` across its model (or member) dimension, for every
combination of the remaining dimensions. `w` must be ordered like the model dimension of
`data`; it is rescaled to sum to 1. The result is a plain `Array` without the model dimension.

# Keywords

  - `correct::Bool = false`: if true, the bias correction n/(n-1) uses the effective sample
    size n = sum(w)^2 / sum(w.^2); otherwise n is the number of models.
"""
function weightedVar(data::YAXArray, w::AbstractVector; correct::Bool = false)
    idx_d = dimnum(data, Data.modelDim(data))
    if size(data, idx_d) != length(w)
        throw(
            DimensionMismatch(
                "size(data, $idx_d) = $(size(data, idx_d)) but length(w) = $(length(w))",
            ),
        )
    end
    n = correct ? sum(w)^2 / sum(w .^ 2) : size(data, idx_d)
    arr = Array(data)
    w_r = reshape(w ./ sum(w), ntuple(i -> i == idx_d ? length(w) : 1, ndims(arr)))
    wavg = sum(arr .* w_r; dims = idx_d) # keeps model dim (size 1) for broadcasting
    var = dropdims(sum(w_r .* (arr .- wavg) .^ 2; dims = idx_d); dims = idx_d)
    return var .* (n / (n - 1))
end

"""
    equalWeights(data::YAXArray; use_members::Bool=true)

Create a weight vector, with equal weight for each model. Distribute weight across
model members if `data` has dimension :member (instead of :model) and `use_members` is true.
If `use_member` is false, each model member is considered a standalone model and all receive
the same weight.

# Keywords

  - `use_members::Bool = true`: if true, each model receives equal weight and among the
    members of each model, the weight is equally distributed; otherwise, each member is treated
    as standalone model.
"""
function equalWeights(data::YAXArray; use_members::Bool = true)
    dimension = hasdim(data, :member) ? :member : :model
    dimnames = dims(data, dimension)
    models = collect(map(x -> split(x, MODEL_MEMBER_DELIM)[1], dimnames))
    n_models = length(unique(models))
    if dimension == :member
        # make sure that the number of members per model is considered
        counts = Data.countMap(models)
        n_members = length(dimnames)
        w =
            use_members ? [1 / n_models * 1 / counts[m] for m in models] :
            repeat([1 / n_members], n_members)
    elseif dimension == :model
        w = [1 / n_models for _ in range(1, n_models)]
    else
        throw(ArgumentError("To compute weights data must have dim :model or dim :member"))
    end
    return YAXArray((dims(data, dimension),), w)
end


"""
    distributeWeightsAcrossMembers(weights::YAXArray, members::Vector{String})

Equally distribute weight for each model over its members.
"""
function distributeWeightsAcrossMembers(weights::YAXArray, members::Vector{String})
    models = Array(dims(weights, :model))
    w_members = map(models) do m
        n_members = count(x -> startswith(x, m * MODEL_MEMBER_DELIM), members)
        w = only(weights[model=At(m)])
        fill(w / n_members, n_members)
    end
    return YAXArray((Dim{:member}(members),), reduce(vcat, w_members))
end


"""
    saveWeightsAsNCFile(weights::ClimWIP; target_path::String)

TODO: needs to be updated, deprecated

# Arguments:

  - `weights`: ClimWIP object to be saved.
  - `target_path`: Path to where weights shall be stored.
"""
function saveWeightsAsNCFile(weights::ClimWIP, target_path::String)
    ds = NCDataset(target_path, "c")
    models = map(x -> string(x), dims(weights.w, :model))
    defDim(ds, "model", length(models))
    # Add a new variable to store the model names
    defVar(ds, "model", Array(models), ("model",))

    # add dimension variables
    function addNCDatasetVar!(ds, dimensions, name)
        defDim(ds, name, length(dimensions))
        defVar(ds, name, Array(dimensions), (name,))
        return nothing
    end
    addNCDatasetVar!(ds, dims(weights.performance_distances, :member), "member")
    addNCDatasetVar!(ds, dims(weights.performance_distances, :variable), "variable")
    addNCDatasetVar!(ds, dims(weights.performance_distances, :diagnostic), "diagnostic")

    # Add actual data weights
    for name in fieldnames(ClimWIP)
        if String(name) in ["w", "wP", "wI", "Di"]
            v = defVar(ds, String(name), Float64, ("model",))
            data = getfield(weights, name)
            v[:] = Array(data)
        elseif String(name) == "independence_distances"
            v = defVar(
                ds,
                String(name),
                Float64,
                ("member", "member", "variable", "diagnostic"),
            )
            v[:, :, :, :] = Array(weights.independence_distances)
        elseif String(name) == "Sij"
            v = defVar(ds, String(name), Float64, ("model", "model"))
            v[:, :] = Array(weights.Sij)
        elseif String(name) == "performance_distances"
            v = defVar(ds, String(name), Float64, ("member", "variable", "diagnostic"))
            v[:, :, :] = Array(weights.performance_distances)
        elseif String(name) == "config"
            # configuration is added as global attributes:
            for config_name in fieldnames(ConfigWeights)
                config_val = getfield(weights.config, config_name)
                config_key = String(config_name)
                if config_key in ["performance", "independence"]
                    for (k, v) in config_val
                        ds.attrib["w_"*config_key*"_"*k] = v
                    end
                elseif config_key != "target_path"
                    # if target path was updated, use updated version here,
                    # not the one that had been saved in weights!
                    ds.attrib[config_key] = config_val
                end
            end
        end
    end
    close(ds)
    return target_path
end


function writeWeightsToDisk(weights::ClimWIP, target_path::String)
    target_path = Data.individuatePath(target_path)
    config = weights.config
    weights = @set weights.config = config
    if endswith(target_path, ".jld2")
        jldsave(target_path; weights = weights)
    elseif endswith(target_path, ".nc")
        saveWeightsAsNCFile(weights, target_path)
    else
        serialize(target_path, weights)
    end
    @info "saved weights to: $(target_path)"
    return target_path
end


"""
    applyWeights(model_data::YAXArray, weights::YAXArray)

Compute the weighted average of model data `data` with given `weights`.

If weights were computed for a superset of the models in `data`, they are normalized
and applied to the subset. Only weights per model (not members) are considered
for now, in the future, members should be considered too.

# Arguments:

  - `model_data::YAXArray`: model predictions. If given for model members, the predictions
    of each model are considered the average value of all members of the respective model.
  - `weights::YAXArray`: if given for each member of a model, these will be summed up to
    yield one value per model.
"""
function applyWeights(model_data::YAXArray, weights::YAXArray)
    if hasdim(weights, :member)
        weights = Data.summarizeMembersVector(weights; fn = sum)
    end
    if hasdim(model_data, :member)
        # take average over model predictions of members of same model
        model_data = Data.summarizeMembersVector(model_data; fn = stats.mean)
    end
    models_weights = dims(weights, :model)
    models = dims(model_data, :model)
    shared_models = intersect(models_weights, models)

    if length(shared_models) == 0
        throw(ArgumentError("No models given for which weights had been computed!"))
    else
        model_data = model_data[model=Where(x->x in shared_models)]
        weights = weights[model=Where(x->x in shared_models)]
        weights = weights ./ sum(weights; dims = :model)
        if length(shared_models) < length(models)
            @warn "Weights renormalized since computed for more models than models in given data."
        end
    end
    if hasdim(weights, :weight)
        results = map(
            x -> weightedAvg(model_data; weights = weights[weight=At(x)]),
            weights.weight,
        )
        results_yax = cat(results...; dims = dims(weights, :weight))
    else
        results_yax = weightedAvg(model_data; weights)
    end
    return YAXArray(dims(results_yax), Array(results_yax), results_yax.properties)
end


function likelihoodWeights(
    vec::Vector{<:Number},
    models::Vector{String},
    distr::Distribution,
    name::String,
)
    return likelihoodWeights(Distributions.pdf(distr, vec), models, name)
end

function likelihoodWeights(
    vec::Vector{<:Number},
    models::Vector{String},
    lh_fn::Function,
    name::String,
    args...;
    kwargs...,
)
    likelihoods = map(x -> lh_fn(x, args...), vec)
    return likelihoodWeights(likelihoods, models, name)
end

function likelihoodWeights(
    likelihoods::Vector{<:Number},
    models::Vector{String},
    name::String,
)
    weights = likelihoods ./ sum(likelihoods)
    return YAXArray((Dim{:model}(models), Dim{:weight}([name])), reshape(weights, :, 1))
end

function likelihoodWeights(vec::AbstractArray{<:Number}, lh_fn::Function, args...)
    # likelihoods = map(x -> lh_fn(x, args...), vec)
    likelihoods = lh_fn.(vec, args...)
    return likelihoods ./ sum(likelihoods)
end


# TODO: add config for independence weight, maybe abstract config struct, that can
# be more general than ConfigWeights.
# return ClimWIP object
function climwipWeights(wP::MMEWeights, wI::MMEWeights; suffix_combined::String = "")
    wIP = wP.w .* wI.w
    wIP = wIP ./ sum(wIP)
    # if isempty(name_combined)
    #     name_combined = join([wP.name, wI.name], "-")
    # end
    # if out == :only_combined
    #     return YAXArray(
    #         (Dim{:model}(lookup(wIP, :model)), Dim{:weight}([name_combined])),
    #         reshape(wIP.data, :, 1)
    #     )
    # else
    # weights_arr = cat([wP.w, wI.w, wIP]..., dims=Dim{:weight}([wP.name, wI.name, name_combined]))
    # return weights_arr
    # end
    name_combined = isempty(suffix_combined) ? "wIP" : "wIP_" * suffix_combined
    weights_arr =
        cat([wP.w, wI.w, wIP]..., dims = Dim{:weight}([wP.name, wI.name, name_combined]))
    return ClimWIP(
        performance_distances = Dict(),
        independence_distances = Dict(),
        Di = YAXArray(rand(1, 1)),
        Sij = YAXArray(rand(1, 1)),
        w = weights_arr,
        config = ConfigWeights(),
    )
end


function climwipWeights(
    weights_perform::AbstractVector{MMEWeights},
    wI::MMEWeights,
    suffix_combined_wP::String;
    suffix_combined::String = "",
)
    models = map(mme -> sort(lookup(mme.w, :model)), weights_perform)
    if length(unique(models)) != 1
        throw(
            ArgumentError(
                "Different performance weight vectors must be defined for the same models!",
            ),
        )
    end

    wP = similar(weights_perform[1].w)
    wP .= 1
    for mme_weights in weights_perform
        wP = @d wP .* mme_weights.w
    end
    wP = wP ./ sum(wP)
    name_wP = isempty(suffix_combined_wP) ? "wP" : "wP_" * suffix_combined_wP
    combined_wP = MMEWeights(w = wP, name = name_wP)
    return climwipWeights(combined_wP, wI; suffix_combined)
end

# functions for climwipWeights with historical performance:
"""
    climwipWeights(
        model_data::DataMap,
        obs_data::DataMap,
        config::ConfigWeights;
        suffix_name::String = "historical"
    )

Compute ClimwipWeights based on RMSE distances between observational data and model-model
pairs.
"""
function climwipWeights(
    model_data::DataMap,
    obs_data::DataMap,
    config::ConfigWeights;
    suffix_name::String = "historical",
    norm_avg_members::Bool = true,
)
    diagnostics_indep = Data.activeDiagnostics(config.independence)
    diagnostics_perform = Data.activeDiagnostics(config.performance)

    config = normalizeConfigWeight(config)
    weights_perform = Data.dict2YAX(config.performance)
    weights_indep = Data.dict2YAX(config.independence)

    dists_perform_all = Data.distancesData(model_data, obs_data, diagnostics_perform)
    dists_indep_all = Data.distancesModels(model_data, diagnostics_indep)

    Di = Data.generalizedDistances(
        dists_perform_all,
        diagnostics_perform,
        weights_perform;
        norm_avg_members,
    )
    Sij = Data.generalizedDistances(
        dists_indep_all,
        diagnostics_indep,
        weights_indep;
        norm_avg_members,
    )

    wP = performanceWeights(Di, config.sigma_performance)
    wI = independenceWeights(Sij, config.sigma_independence)

    w = wP .* wI
    w = w ./ sum(w)

    names_weights = String.(map(x -> join([x, suffix_name], "-"), ["wIP", "wI", "wP"]))
    weights_arr = cat([w, wI, wP]..., dims = Dim{:weight}(names_weights))

    # save dists and diagnostics as dictionaries
    dists_perform, dists_indep = Dict(), Dict()
    for (diag, dists) in zip(diagnostics_perform, dists_perform_all)
        dists_perform[diag] = dists
    end
    for (diag, dists) in zip(diagnostics_indep, dists_indep_all)
        dists_indep[diag] = dists
    end

    return ClimWIP(
        performance_distances = dists_perform,
        independence_distances = dists_indep,
        Di = Di,
        Sij = Sij,
        w = weights_arr,
        config = config,
    )
end


function performanceWeights(
    model_data::DataMap,
    obs_data::DataMap,
    diagnostics::AbstractVector{<:String};
    suffix_name::String = "",
    sigma_D::Number = 1/sqrt(2),
)
    dists_perform_all = Data.distancesData(model_data, obs_data, diagnostics)
    dists_perform_all = Data.summarizeMembers.(dists_perform_all)
    models = collect(lookup(dists_perform_all[1], :model))
    wPs = Vector{MMEWeights}(undef, length(diagnostics))
    for (i, d) in enumerate(diagnostics)
        wP_unnormalized = exp.(-Array(dists_perform_all[i].data) ./ (2*sigma_D^2))
        wP = wP_unnormalized ./ sum(wP_unnormalized)
        wPs[i] =
            MMEWeights(w = YAXArray((Dim{:model}(models),), wP), name = d * suffix_name)
    end
    return wPs
end


"""
    climwipWeights(
        dists_indep_all::YAXArray,
        dists_perform_all::YAXArray,
        config::ConfigWeights;
        suffix_name::String = "climwip"
    )

Compute weight for each model in multi-model ensemble according to approach
from Brunner, Lukas, Angeline G. Pendergrass, Flavio Lehner,
Anna L. Merrifield, Ruth Lorenz, and Reto Knutti. “Reduced Global Warming
from CMIP6 Projections When Weighting Models by Performance and
Independence.” Earth System Dynamics 11, no. 4 (November 13, 2020):
995–1012. https://doi.org/10.5194/esd-11-995-2020.

# Arguments:

  - `dists_indep_all::YAXArray`: RMSEs between pairs of models for all
    combinations of variables and diagnostics; has dimensions 'member1', 'member2', 'variable',
    'diagnostic'.
  - `dists_perform_all::YAXArray`: RMSEs between model and observational data for all
    combinations of variables and diagnostics; has dimensions 'member', 'variable', 'diagnostic'.
  - `config::ConfigWeights`: Parameters specifiying the relative contributions of each
    combination of variable and diagnostic.
  - `suffix_name::String`: added to name of each type of weights, s.t. names are: wP-suffix,
    wI-suffix, combined-suffix (default 'climwip').
"""
function climwipWeights(
    dists_indep_all::YAXArray,
    dists_perform_all::YAXArray,
    config::ConfigWeights;
    suffix_name::String = "historical",
)
    config = normalizeConfigWeight(config)
    weights_perform = Data.dict2YAX(config.performance)
    weights_indep = Data.dict2YAX(config.independence)

    Di = Data.generalizedDistances(dists_perform_all, weights_perform)
    Sij = Data.generalizedDistances(dists_indep_all, weights_indep)

    wP = performanceWeights(Di, config.sigma_performance)
    wI = independenceWeights(Sij, config.sigma_independence)

    w = wP .* wI
    w = w ./ sum(w)

    names = String.(map(x -> join([x, suffix_name], "-"), ["wIP", "wI", "wP"]))
    weights_arr = cat([w, wI, wP]..., dims = Dim{:weight}(names))
    return ClimWIP(
        performance_distances = dists_perform_all, # TODO: this will fail as performance_distances expects a Dict, not a YAXArray
        independence_distances = dists_indep_all,  # TODO: same here
        Di = Di,
        Sij = Sij,
        w = weights_arr,
        config = config,
    )
end


"""
    performanceWeights(Di::AbstractArray, sigmaD::Number)

Compute the ClimWIP performance weight for each model i with generalized distances `Di`.

```math
w^{P}_i = a_0 \\cdot \\frac{e^{-(\\frac{D_i}{\\sigma_D})^2}}{N}
```

# Arguments:

  - `Di::YAXArray`: generalized distances Di for each model
  - `sigmaD::Number`: free shape parameter for impact of performance weights
"""
function performanceWeights(Di::YAXArray, sigmaD::Number)
    performances = exp.(.-abs2.(Di ./ sigmaD))
    return performances ./ sum(performances)
end

function performanceWeights(dists_perform_all::YAXArray, config::ConfigWeights)
    weights = Data.dict2YAX(Data.normalizeDict(config.performance))
    Di = Data.generalizedDistances(dists_perform_all, weights)
    return performanceWeights(Di, config.sigma_performance)
end


"""
    independenceWeights(Sij::YAXArray, sigmaS::Number)

Compute the independence weight for each model i with generalized distances between pairs of
models, `Sij`.

```math
w^{I}_i = a_0 \\cdot \\frac{1}{1 + \\sum_{j \\ne i} e^{-\\left( \\frac{S_{ij}}{\\sigma_S} \\right)^2}}
```

# Arguments:

  - `Sij`: generalized distances for each pair of models with dimensions 'model1', 'model2'
  - `sigmaS`: free shape parameter for impact of independence weights
"""
function independenceWeights(Sij::YAXArray, sigmaS::Number)
    # note: (+1 in eq. in paper is from when model is compared to itself since exp(0)=1)
    independences = sum(exp.(.-abs2.(Sij ./ sigmaS)), dims = :model2)
    independences = dropdims(independences, dims = :model2)
    independences = DD.set(independences, :model1 => :model)
    independences = 1 ./ independences
    return independences ./ sum(independences)
end

function independenceWeights(dists_indep_all::YAXArray, config::ConfigWeights)
    weights = Data.dict2YAX(Data.normalizeDict(config.independence))
    Sij = Data.generalizedDistances(dists_indep_all, weights)
    return independenceWeights(Sij, config.sigma_independence)
end


function normalizeConfigWeight(config::ConfigWeights)
    perform = Data.normalizeDict(config.performance)
    indep = Data.normalizeDict(config.independence)
    return ConfigWeights(
        perform,
        indep,
        config.sigma_performance,
        config.sigma_independence,
    )
end


function brier(p_hat::Number, outcome::Int)
    if outcome != 1 && outcome != 0
        throw(
            ArgumentError(
                "Event can either be observed (1) or not (0), input must be a number!",
            ),
        )
    end
    return (p_hat - outcome)^2
end


"""
    rps(p_hat::Vector{<:Number}, cat::Int)
"""
function rps(p_hat::Vector{<:Number}, cat::Int)
    if cat > length(p_hat)
        throw(
            ArgumentError(
                "The length of the forecast probability vector ($p_hat) is smaller then the observed category ($cat)",
            ),
        )
    end
    cdf_p = cumsum(p_hat)
    obs = zeros(length(p_hat))
    obs[cat] = 1
    cdf_obs = cumsum(obs)
    return sum((cdf_p .- cdf_obs) .^ 2)
end

"""
    crps(samples::AbstractVector{<:Union{Missing, Number}}, obs::Number)

Return Continuous Ranked Probability Score (CRPS) for predicted `samples` and observation `obs`.

Quantifies how good the forecast samples are a prediction for the given observation.
Use closed Form definition of CRPS.

# Arguments:

  - `samples::AbstractVector{<:Union{Missing, Number}}`: vector of predictions.
  - `obs::Number`:: single observation.
"""
function crps(samples::AbstractVector{<:Union{Missing,Number}}, obs::Number)
    # expected absolute error between forecast points and observation
    ev_obs = stats.mean(abs.(samples .- obs))
    # expected absolute difference between two random forecast points (each sample pair)
    ev_pairs = stats.mean(abs.(samples .- samples'))
    return ev_obs - 0.5 * ev_pairs
end


"""
    crps(samples::YAXArray{<:Union{Missing, Number}}, obs::YAXArray)

Compute Continuous Ranked Probability Score (CRPS) for predicted `samples` and observation `obs`.

# Arguments:

  - `samples`: must have at least one more dimension than :model or :member (e.g. model x lon x lat)
  - `obs`: must have the same dimensions as `samples` except for the model dimension (:model or :member)
    which is only present in `samples`.
"""
function crps(samples::YAXArray{<:Union{Missing,Number}}, obs::YAXArray)
    model_dim = Data.modelDim(samples)
    dimensions = otherdims(samples, model_dim)
    if length(dimensions) == 0
        throw(
            ArgumentError(
                "for observations that are single values, use single value as input arg to crps for obs! ",
            ),
        )
    end
    if dimensions != dims(obs)
        throw(ArgumentError("Models and observations must be defined on same grid!"))
    end
    values = YAXArray(dimensions, ones(size(dimensions)))
    for (I, slice) in zip(CartesianIndices(obs), eachslice(samples; dims = dimensions))
        values[I] = crps(collect(slice), only(obs[I]))
    end
    return values
end


function crpss(
    samples_forecast::AbstractVector,
    samples_baseline::AbstractVector,
    obs::Number,
)
    crps_fc = crps(samples_forecast, obs)
    crps_baseline = crps(samples_baseline, obs)
    return 1 - (crps_fc / crps_baseline)
end

function crpss(crps_fc::T, crps_baseline::T) where {T<:Union{Matrix,Number}}
    result = 1 .- (crps_fc ./ crps_baseline)
    return result
end

"""
crpss(samples_forecast::YAXArray, samples_baseline::YAXArray, observations::YAXArray})

Compute Continuous Ranked Probability Skill Score for forecast with respect to baseline.

For every timestep there are predicted samples of the forecast (`samples_forecast`) and of
the baseline `samples_baseline` (respectively one per model in the ensemble) and for every
timestep there is exactly one observation. The CRPSS is based on the average CRPS across timesteps.

# Arguments:

  - `samples_forecast::YAXArray`: must have dimension :time and :model or :member
  - `samples_baseline::YAXArray`: must have dimension :time and :model or :member
  - `observations::YAXArray`: must have only dimension :time
"""
function crpss(
    samples_forecast::YAXArray,
    samples_baseline::YAXArray,
    observations::YAXArray,
)
    Data.throwErrorIfDimMissing(samples_forecast, :time)
    Data.throwErrorIfDimMissing(samples_baseline, :time)
    Data.throwErrorIfDimMissing(observations, :time)
    timesteps = lookup(samples_forecast, :time)
    dims_fc = otherdims(samples_forecast, (:time, Data.modelDim(samples_forecast)))
    dims_bl = otherdims(samples_baseline, (:time, Data.modelDim(samples_baseline)))
    dims_obs = otherdims(observations, :time)
    if (dims_fc != dims_bl) || (dims_fc != dims_obs)
        throw(
            ArgumentError(
                "forecast, baseline and observation must all have the same dimensions!",
            ),
        )
    end
    start_y, end_y = Dates.year.(timesteps[[1, end]])
    n_years = end_y - start_y + 1

    n_dims = length(dims_fc)
    crps_forecast = n_dims == 0 ? zeros(n_years) : zeros(size(dims_fc)..., n_years)
    crps_baseline = n_dims == 0 ? zeros(n_years) : zeros(size(dims_fc)..., n_years)
    indices = [Colon() for _ = 1:n_dims]
    for ts in range(1, n_years)
        if n_dims == 0
            crps_forecast[ts] = crps(samples_forecast[time=ts], observations[time=ts])
            crps_baseline[ts] = crps(samples_baseline[time=ts], observations[time=ts])
        else
            crps_forecast[indices..., ts] =
                crps(samples_forecast[time=ts], observations[time=ts])
            crps_baseline[indices..., ts] =
                crps(samples_baseline[time=ts], observations[time=ts])
        end
    end
    # take mean over last dimension time
    crps_fc = dropdims(stats.mean(crps_forecast, dims = n_dims + 1), dims = n_dims + 1)
    crps_baseline =
        dropdims(stats.mean(crps_baseline, dims = n_dims + 1), dims = n_dims + 1)
    result = crpss(crps_fc, crps_baseline)
    return n_dims > 0 ? YAXArray(dims_fc, result) : result
end


# Note: this function does not call crpss with the weighted samples because the weighted samples model dimension differs at every time step...!
"""
    crpss_weighted(samples::YAXArray, observations::YAXArray, weights::YAXArray; n::Int=1000)

Compute Continuous Ranked Probability Skill Score for weighted vs. unweighted predictions for timeseries.

For every timestep there are predicted samples, one per model in the ensemble and for
every timestep there is exactly one observation. The CRPSS is based on the average CRPS
across timesteps.

# Arguments:

  - `samples::YAXArray`: must have dimension :time and :model or :member
  - `observations::YAXArray`: must have only dimension :time
  - `weights::YAXArray`: must have same model dimension as `samples` (:model or :member)
  - `n::Int=1000`: length sample vector for computing weighted samples
"""
function crpss_weighted(
    samples::YAXArray,
    observations::YAXArray,
    weights::YAXArray;
    n::Int = 1000,
)
    level_predictions = Data.modelDim(samples)
    level_weights = Data.modelDim(weights)
    if level_weights != level_predictions
        throw(
            ArgumentError(
                "Predictions and weights must be defined on the same level. Found: Predictions: $level_predictions, Weights: $level_weights.",
            ),
        )
    end
    Data.throwErrorIfDimMissing(samples, :time)
    Data.throwErrorIfDimMissing(observations, :time)
    timesteps = lookup(samples, :time)
    if Dates.year.(timesteps) != Dates.year.(lookup(observations, :time))
        throw(
            ArgumentError(
                "forecast and observations must all be defined for the same time points!",
            ),
        )
    end
    start_y, end_y = Dates.year.(timesteps[[1, end]])
    n_years = end_y - start_y + 1
    dimensions = otherdims(samples, (:time, level_predictions))
    n_dims = length(dimensions)
    crps_weighted = n_dims == 0 ? zeros(n_years) : zeros(size(dimensions)..., n_years)
    crps_unweighted = n_dims == 0 ? zeros(n_years) : zeros(size(dimensions)..., n_years)
    indices = [Colon() for _ = 1:n_dims]
    for ts in range(1, n_years)
        forecast_samples = samples[time=ts]
        weighted_samples = weightSamples(forecast_samples, weights; n)
        #weighted_samples_indices = rand(Distributions.Categorical(weights), n)
        if n_dims == 0
            crps_weighted[ts] = crps(collect(weighted_samples), only(observations[time=ts]))
            crps_unweighted[ts] =
                crps(collect(forecast_samples), only(observations[time=ts]))
        else
            crps_weighted[indices..., ts] = crps(weighted_samples, observations[time=ts])
            crps_unweighted[indices..., ts] = crps(forecast_samples, observations[time=ts])
        end
    end
    # take mean over last dimension time
    crps_fc = dropdims(stats.mean(crps_weighted, dims = n_dims + 1), dims = n_dims + 1)
    crps_baseline =
        dropdims(stats.mean(crps_unweighted, dims = n_dims + 1), dims = n_dims + 1)
    if n_dims > 0
        result = YAXArray(dimensions, crpss(crps_fc, crps_baseline))
    else
        result = crpss(only(crps_fc), only(crps_baseline))
    end
    return result
end

"""
    crpss_weighted(samples::YAXArray, observed::Number, weights::YAXArray)

Compute Continuous Ranked Probability Skill Score for weighted vs. unweighted predictions.

`samples` is one prediction per model in the ensemble, `observed` is the observed value.

# Arguments:

  - `samples::YAXArray`: must have dimension :model or :member
  - `observed::Number`:
  - `weights::YAXArray`: must have same model dimension as `samples` (:model or :member)
  - `n::Int=1000`: length sample vector for computing weighted samples
"""
function crpss_weighted(
    samples::YAXArray,
    observed::Number,
    weights::YAXArray;
    n::Int = 1000,
)
    level_predictions = Data.modelDim(samples)
    level_weights = Data.modelDim(weights)
    if level_weights != level_predictions
        throw(
            ArgumentError(
                "Predictions and weights must be defined on the same level. Found: Predictions: $level_predictions, Weights: $level_weights.",
            ),
        )
    end
    weighted_samples = weightSamples(samples, weights; n)
    crps_weighted = crps(weighted_samples, observed)
    crps_unweighted = crps(samples, observed)
    return 1 - (crps_weighted / crps_unweighted)
end

"""
    weightSamples(samples::YAXArray, weights::YAXArray; n::Int = 1000)

Repeat each entry in `samples` proportional to respective value given in `weights` so that
the returned vector has `n` entries.

# Arguments:

  - `samples::YAXArray`: must have dimension :model or :member.
  - `weights::YAXArray`: must have same model dimension as `samples` (:model or :member).
  - `n::Int = 1000`: length of returned vector.
"""
function weightSamples(samples::YAXArray, weights::YAXArray; n::Int = 1000)
    level_predictions = Data.modelDim(samples)
    level_weights = Data.modelDim(weights)
    if level_weights != level_predictions
        throw(
            ArgumentError(
                "Predictions and weights must be defined for the same models. Found: Predictions: $level_predictions, Weights: $level_weights.",
            ),
        )
    end
    weights_n = rand(Distributions.Multinomial(n, weights))
    model_names = collect(lookup(samples, level_predictions))
    models = Vector{String}(undef, n)
    samples_mat = Array(samples)
    dimensions = otherdims(samples, level_predictions)
    n_dims = length(dimensions)
    weighted_samples =
        n_dims == 0 ? Array{eltype(samples_mat)}(undef, n) :
        Array{eltype(samples_mat)}(undef, size(dimensions)..., n)
    indices = [Colon() for _ = 1:n_dims]
    pos = 1
    for (i, nb) in enumerate(weights_n)
        if n_dims == 0
            weighted_samples[pos:(pos+nb-1)] .= samples_mat[indices..., i]
        else
            weighted_samples[indices..., pos:(pos+nb-1)] .= samples_mat[indices..., i]
        end
        models[pos:(pos+nb-1)] .= model_names[i]
        pos += nb
    end
    return YAXArray((dimensions..., Dim{level_predictions}(models)), weighted_samples)
end


function computeLLInverseMSE(
    data::YAXArray,
    obs::YAXArray;
    best_model::Union{YAXArray,Nothing} = nothing,
)
    mses = Data.distancesData(data, obs; metric = :mse)
    if hasdim(mses, :member)
        mses = Data.summarizeMembers(mses)
    end
    mses_best =
        isnothing(best_model) ? minimum(mses) :
        Data.distancesData(best_model, obs; metric = :mse)
    return log.(mses_best ./ mses)
end


function computeLLInverseMSE(
    data::AbstractArray,
    obs::AbstractArray,
    latitudes::AbstractArray{<:Real},
    idx_model::Int,
    model_names::AbstractArray{String},
    best_model::AbstractArray;
    summarize_members::Bool = true,
)
    T = promote_type(eltype(data), eltype(obs), eltype(best_model))
    mses = Data.distancesData(data, obs, latitudes; metric = :mse, idx_model)
    if summarize_members
        mses = Data.summarizeMembers(mses, 1, model_names)
    end
    if isempty(best_model)
        mses_best = fill(T(minimum(mses)), size(mses))
    else
        mses_best = Array{T}(
            Data.distancesData(best_model, obs, latitudes; metric = :mse, idx_model),
        )
    end
    return log.(mses_best ./ mses)
end


"""
    llInverseMSE(data::YAXArray, obs::YAXArray)

Compute log likelihood for every diagnostic in `data`. Return a YAXArray with dimensions
'model' and 'diagnostic' if `data` has dimension 'diagnostic'.
"""
function llInverseMSE(
    data::YAXArray,
    obs::YAXArray;
    best_model::Union{YAXArray,Nothing} = nothing,
)
    diagnostics = hasdim(data, :diagnostic) ? lookup(data, :diagnostic) : nothing
    model_dim = Data.modelDim(data)
    models =
        model_dim==:member ? lookup(Data.summarizeMembers(data), :model) :
        lookup(data, :model)

    if !isnothing(diagnostics)
        lls = zeros(length(models), length(diagnostics))
        for (i, d) in enumerate(diagnostics)
            bm = isnothing(best_model) ? nothing : best_model[diagnostic=At(d)]
            lls[:, i] .= computeLLInverseMSE(
                data[diagnostic=At(d)],
                obs[diagnostic=At(d)];
                best_model = bm,
            )
        end
        lls = YAXArray((Dim{:model}(models), Dim{:diagnostic}(diagnostics)), lls)
    else
        lls = YAXArray(
            (Dim{:model}(models),),
            Array(computeLLInverseMSE(data, obs; best_model)),
        )
    end
    return lls
end


"""
    llInverseMSE(
        data::AbstractArray,
        obs::AbstractArray,
        model_names::AbstractArray{String}, # if summarize_members is true these refer to members
        latitudes::AbstractArray{<:Real},
        model_dim::Int,
        summarize_members::Bool,
        diagnostic_dim::Int;
        best_model::Union{AbstractArray, Nothing}=nothing
    )

Compute log likelihood for every diagnostic in `data`. Return an Array with dimensions
'model' and 'diagnostic' if `data` has dimension 'diagnostic'.
"""
function llInverseMSE(
    data::AbstractArray,
    obs::AbstractArray,
    model_names::AbstractArray{String}, # if summarize_members is true these refer to members
    latitudes::AbstractArray{<:Real},
    model_dim::Int,
    summarize_members::Bool,
    diagnostic_dim::Int, # set to 0 if not present
    best_model::AbstractArray,
)
    T = promote_type(eltype(data), eltype(obs), eltype(best_model))
    n_models = length(model_names)
    if diagnostic_dim != 0
        n_diagnostics = size(data)[diagnostic_dim]
        lls = zeros(T, n_models, n_diagnostics)
        for k = 1:n_diagnostics
            bm =
                !isempty(best_model) ? Array{T}(selectdim(best_model, diagnostic_dim, k)) :
                Array{T}(best_model)
            lls[:, k] .= computeLLInverseMSE(
                Array{T}(selectdim(data, diagnostic_dim, k)),
                Array{T}(selectdim(obs, diagnostic_dim, k)),
                latitudes,
                model_dim,
                model_names,
                bm;
                summarize_members,
            )
        end
    else
        lls = computeLLInverseMSE(
            data,
            obs,
            latitudes,
            model_dim,
            model_names,
            best_model;
            summarize_members,
        )
    end
    return lls
end


"""
    computeWeights(lls::YAXArray, w_diagnostics::YAXArray)

# Arguments:

  - `lls::YAXArray`: log likelihoods, must have dimensions 'model', 'diagnostic'
  - `diagnostic::YAXArray`: must have dimension 'diagnostic' with the same values as in `lls`
  - `adjust_w::Bool` If true (default), `w_diagnostics` is normalized to sum to 1 and scaled by
    the number of diagnostics, otherwise `w_diagnostics` is not changed at all.
"""
function computeWeights(lls::YAXArray, w_diagnostics::YAXArray; adjust_w::Bool = true)
    d_lls = lookup(lls, :diagnostic)
    d_w = lookup(w_diagnostics, :diagnostic)
    if d_lls != d_w
        throw(ArgumentError("diagnostics must be identical with diagnostics for weights"))
    end
    nb_diagnostics = length(filter(x -> x > 0, w_diagnostics))

    n_a = adjust_w ? (w_diagnostics ./ sum(w_diagnostics)) .* nb_diagnostics : w_diagnostics
    lls_combined = lls * n_a # matrix multiplication, same as sum(lls .* n_a, dims=2)
    likelihoods = exp.(lls_combined)
    return likelihoods ./ sum(likelihoods)
end


"""
    computeWeights(lls::YAXArray)

# Arguments:

  - `lls::YAXArray`: log likelihoods, must have dimension 'model' and possibly 'diagnostic' as
    second dimension. If several diangostics, equal weights for each are used (lls just summed up).
"""
function computeWeights(lls::YAXArray)
    if length(size(lls)) == 2
        lls = sum(lls; dims = 2)
    end
    likelihoods = exp.(lls)
    return likelihoods ./ sum(likelihoods)
end


function softmax(scores)
    exponentiated = exp.(scores .- maximum(scores)) # subtract max for numerical stability
    return exponentiated ./ sum(exponentiated)
end


function formatZSamples(samples, n_models; list_chains::Bool = false)
    n_iter, _, n_chains = size(samples.value)
    zsamples = zeros(n_iter, n_models, n_chains)
    for c = 1:n_chains
        for m = 1:n_models
            zsamples[:, m, c] .= samples.value[:, Symbol("z[$m]"), c]
        end
    end
    return list_chains ? chainsAsList(zsamples, n_chains, n_models) : zsamples
end

function chainsAsList(samples_mat, n_chains, n_models)
    weights = Vector(undef, n_chains)
    for c = 1:n_chains
        weights[c] = map(x -> samples_mat[:, x, c], 1:n_models)
    end
    return weights
end

function convertZSamplesToWeights(samples, n_models; as_matrix::Bool = true)
    zsamples = formatZSamples(samples, n_models)
    n_iter, _, n_chains = size(samples.value)
    psamples = zeros(n_iter, n_models, n_chains)
    for c = 1:n_chains
        for i = 1:n_iter
            psamples[i, :, c] .= softmax(zsamples[i, :, c])
        end
    end
    return !as_matrix ? chainsAsList(psamples, n_chains, n_models) : psamples
end


"""
    bmaCombinedDiagnostics(
        data::AbstractArray, obs::AbstractArray, wn_diagnostics::AbstractArray
    )

# Arguments:

  - `data::AbstractArray`: normal distributed model data
  - `obs::AbstractArray`: observed data for same time/location as `data`
  - `wn_diagnostics::AbstractArray`: weights for guassian distributed diagnostics. Do not have to sum to 1.
    Should not contain zero entries! (would do a lot of unnecessary work)
"""
@model function bmaCombinedDiagnostics(
    data::AbstractArray,
    obs::AbstractArray,
    wn_diagnostics::AbstractArray,
)
    s1, s2, n_models, n_diagnostics = size(data)
    z ~ MvNormal(FillArrays.Zeros(n_models), I)
    w = softmax(z)

    T = eltype(z)
    sigma_sq = Vector{T}(undef, n_diagnostics)
    logw = log.(w)
    log2pi = T(log(2 * pi))

    for k = 1:n_diagnostics
        sigma_sq[k] ~ InverseGamma(2, 3)
        log_sigma_sq = log(sigma_sq[k])
        logL = zero(T)
        summed_logs = Vector{T}(undef, n_models)
        for l1 = 1:s1
            for l2 = 1:s2
                x = obs[l1, l2, k]
                for i = 1:n_models
                    mu = data[l1, l2, i, k]
                    logpdf_gaussian =
                        -0.5 * (log2pi + log_sigma_sq) - 0.5 * (x - mu)^2 / sigma_sq[k]
                    summed_logs[i] = logw[i] + logpdf_gaussian
                end
                m = maximum(summed_logs)
                s = zero(T)
                @inbounds for i = 1:n_models
                    s += exp(summed_logs[i] - m)
                end
                logL += log(s) + m
                # muuuch slower due to allocations:
                #summed_logs .-= maximum(summed_logs)
                #logL += log(sum(exp.(summed_logs)))
            end
        end
        @addlogprob! wn_diagnostics[k] * logL
    end
end


"""
    bmaCombinedDiagnostics(
        data::AbstractArray, obs::AbstractArray, wn_diagnostics::AbstractArray,
    )

# Arguments:

  - `data::AbstractArray`: normal distributed model data
  - `obs::AbstractArray`: observed data for same time/location as `data`
  - `wn_diagnostics::AbstractArray`: weights for guassian distributed diagnostics. Do not have to sum to 1.
    Should not contain zero entries! (would do a lot of unnecessary work)
  - `data_other::AbstractArray`: e.g. ECS values for every model
  - `distr_other`: e.g., pdf for ECS
  - `wn_other`: weight for other diagnostic (not gaussian)
"""
@model function bmaCombinedDiagnostics(
    data::AbstractArray,
    obs::AbstractArray,
    wn_diagnostics::AbstractArray,
    data_other::AbstractArray,
    distr_other,
    wn_other::T,
) where {T<:Number}
    s1, s2, n_models, n_diagnostics = size(data)
    z ~ MvNormal(Zeros(n_models), I)
    w = softmax(z)

    expected_val = sum(w .* data_other)
    @addlogprob! wn_other * log(distr_other(expected_val))

    Tz = eltype(z)
    sigma_sq = Vector{Tz}(undef, n_diagnostics)
    logw = log.(w)
    log2pi = Tz(log(2 * pi))

    for k = 1:n_diagnostics
        sigma_sq[k] ~ InverseGamma(2, 3)
        log_sigma_sq = log(sigma_sq[k])
        logL = zero(Tz)
        summed_logs = Vector{Tz}(undef, n_models)
        for l1 = 1:s1
            for l2 = 1:s2
                x = obs[l1, l2, k]
                for i = 1:n_models
                    mu = data[l1, l2, i, k]
                    logpdf_gaussian =
                        -0.5 * (log2pi + log_sigma_sq) - 0.5 * (x - mu)^2 / sigma_sq[k]
                    summed_logs[i] = logw[i] + logpdf_gaussian
                end
                m = maximum(summed_logs)
                s = zero(Tz)
                @inbounds for i = 1:n_models
                    s += exp(summed_logs[i] - m)
                end
                logL += log(s) + m
                # muuuch slower due to allocations:
                #summed_logs .-= maximum(summed_logs)
                #logL += log(sum(exp.(summed_logs)))
            end
        end
        @addlogprob! wn_diagnostics[k] * logL
    end
end


function logsumexp(data::AbstractArray{T}) where {T<:Number}
    n = length(data)
    summed_logs = Vector{T}(undef, n)
    for i = 1:n
        summed_logs[i] = log(data[i])
    end
    m = maximum(summed_logs)
    s = zero(T)
    @inbounds for i = 1:n
        s += exp(summed_logs[i] - m)
    end
    return log(s) + m
end


"""
# Arguments:

  - `data::AbstractArray`: dimensions 'lon' x 'lat' x 'model' x 'diagnostic'
  - `obs::AbstractArray`: dimensions 'lon' x 'lat' x 'diagnostic'
  - `wn_diagnostics::AbstractArray`: probabilities assigned to each diagnostic in `data` (in same order)
  - `prior_params::AbstractArray`: parameters for Dirichlet prior
  - `area_weights`:: area weights to account for different grid cell areas, size equal to first dimensions of `data` and `obs` (lon x lat)
"""
@model function weightedAvgModel(
    data::AbstractArray,
    obs::AbstractArray,
    wn_diagnostics::AbstractArray,
    prior_params::AbstractArray,
    area_weights::AbstractArray,
)
    n_diagnostics = size(data, 4)

    w ~ Dirichlet(prior_params)
    T = eltype(w)
    weighted_avg = weightedAvg(data, w, 3) # model is third dimension
    sigma_sq = Vector{T}(undef, n_diagnostics)

    for d = 1:n_diagnostics
        sigma_sq[d] ~ InverseGamma(2, 3)
        covariance = Diagonal(vec((1 ./ area_weights) .* sigma_sq[d]))
        logL = Distributions.logpdf(
            MvNormal(vec(weighted_avg[:, :, d]), covariance),
            vec(obs[:, :, d]),
        )
        @addlogprob! wn_diagnostics[d] * logL
    end
end



"""
# Arguments:

  - `data::AbstractArray`: dimensions 'lon' x 'lat' x 'model' x 'diagnostic'
  - `obs::AbstractArray`: dimensions 'lon' x 'lat' x 'diagnostic'
  - `wn_diagnostics::AbstractArray`: probabilities assigned to each diagnostic in `data` (in same order)
  - `prior_params::AbstractArray`: parameters for Dirichlet prior
  - `area_weights`:: area weights to account for different grid cell areas, size equal to first dimensions of `data` and `obs`
"""
@model function weightedAvgModel(
    data::AbstractArray,
    obs::AbstractArray,
    wn_diagnostics::AbstractArray,
    prior_params::AbstractArray,
    hyperprior_sigma::AbstractArray,
    area_weights::AbstractArray,
)
    n_diagnostics = size(data, 4)

    w ~ Dirichlet(prior_params)
    T = eltype(w)
    weighted_avg = weightedAvg(data, w, 3) # model is third dimension
    sigma_sq = Vector{T}(undef, n_diagnostics)

    a ~ Uniform(hyperprior_sigma...)
    b ~ Uniform(hyperprior_sigma...)

    for d = 1:n_diagnostics
        sigma_sq[d] ~ InverseGamma(a, b)
        covariance = Diagonal(vec((1 ./ area_weights) .* sigma_sq[d]))
        logL = Distributions.logpdf(
            MvNormal(vec(weighted_avg[:, :, d]), covariance),
            vec(obs[:, :, d]),
        )
        @addlogprob! wn_diagnostics[d] * logL
    end
end

@model function weightedAvgModelECS(data::AbstractArray, lh_fn::Function, inflate_lh::Bool)
    n_models = length(data)
    z ~ MvNormal(zeros(n_models), I)
    w = softmax(z)
    lambda = inflate_lh ? n_models : 1
    @addlogprob! lambda * log(lh_fn(sum(data .* w)))
end


@model function weightedAvgModelECS(
    data::AbstractArray,
    dirichlet_params::AbstractArray,
    lh_fn::Function,
    inflate_lh::Bool,
)
    w ~ Dirichlet(dirichlet_params)
    lambda = inflate_lh ? length(data) : 1
    @addlogprob! lambda * log(lh_fn(sum(data .* w)))
end


@model function weightedAvgModelECSMassoud(data::AbstractArray, lh_fn::Function)
    n_models = length(data)
    z = Vector(undef, n_models)
    for i = 1:n_models
        z[i] ~ Uniform(0, 1)
    end
    w = z .^ 8 ./ sum(z .^ 8)
    @addlogprob! log(lh_fn(sum(data .* w)))
end




"""
# Arguments:
"""
@model function weightedAvgModelCombined(
    data::AbstractArray,
    obs::AbstractArray,
    wn_diagnostics::AbstractArray,
    dirichlet_params::AbstractArray,
    hyperprior_sigma::AbstractArray,
    area_weights::AbstractArray,
    ecs_data::AbstractArray,
    weigh_lh::Bool,
    lh_fn_ecs::Function,
)
    n_diagnostics = size(data, 4)

    w ~ Dirichlet(dirichlet_params)
    T = eltype(w)
    weighted_avg = weightedAvg(data, w, 3) # model is third dimension
    sigma_sq = Vector{T}(undef, n_diagnostics)

    if !weigh_lh
        wn_diagnostics[:] .= 1
    end

    a ~ Uniform(hyperprior_sigma...)
    b ~ Uniform(hyperprior_sigma...)

    for d = 1:n_diagnostics
        sigma_sq[d] ~ InverseGamma(a, b)
        covariance = Diagonal(vec((1 ./ area_weights) .* sigma_sq[d]))
        logL = Distributions.logpdf(
            MvNormal(vec(weighted_avg[:, :, d]), covariance),
            vec(obs[:, :, d]),
        )
        @addlogprob! wn_diagnostics[d] * logL
    end

    # lambda = weigh_lh ? length(ecs_data) : 1
    # @addlogprob! lambda * log(lh_fn_ecs(sum(ecs_data .* w)))
end



"""
    function drawFromSamples(samples, n_iter::Int, n_chains::Int, n_models::Int)

# Arguments:

  - `samples`: rows are iterations, the first 'n_models' columns are the model weights.
"""
function drawFromSamples(samples, n_iter::Int, n_chains::Int, n_models::Int)
    weights_list = map(c -> samples.value[:, 1:n_models, c], 1:n_chains)
    weights_mat = zeros(n_iter, n_models, n_chains)
    for i = 1:n_chains
        weights_mat[:, :, i] .= weights_list[i][:, 1:n_models]
    end
    return (weights_mat, weights_list)
end

"""
# Arguments:

  - `model`:
  - `n_iter`:
  - `n_chains::Int`:
  - `n_models::Int`:
  - `from_prior::Bool`: if true sample from prior, otherwise use NUTS sampler
"""
function drawFromModel(
    model,
    n_iter::Int,
    n_chains::Int,
    n_models::Int;
    from_prior::Bool = false,
)
    if from_prior
        @info "Draw from Prior"
        samples = Turing.sample(model, Prior(), MCMCThreads(), n_iter, n_chains)
    else
        samples = Turing.sample(model, NUTS(), MCMCThreads(), n_iter, n_chains)
    end
    weights_mat, weights_list = drawFromSamples(samples, n_iter, n_chains, n_models)
    return (samples, weights_mat, weights_list)
end


# as done in Massoud paper
"""
# Arguments:

  - `prior_weights::AbstractArray`: n_samples x n_models
"""
function sampleMC(
    data::YAXArray,
    lh_fn::Function,
    n_samples::Int;
    prior_weights::AbstractArray = [],
)
    if isempty(prior_weights)
        prior_weights = rand(n_samples, length(data)) .^ 8
        prior_weights = prior_weights ./ sum(prior_weights; dims = 2)
    end
    likelihoods = Vector(undef, n_samples)
    for i = 1:n_samples
        w = prior_weights[i, :]
        val = weightedAvg(data, w, 1)[1]
        likelihoods[i] = lh_fn(val)
    end
    indices_high_to_low = sortperm(likelihoods, rev = true)
    likelihoods_sorted = likelihoods[indices_high_to_low]
    prior_weights_sorted = prior_weights[indices_high_to_low, :]

    indices = 1:Int(round((2/3)*n_samples))
    posterior_weights = prior_weights_sorted[indices, :]

    return (prior_weights_sorted, posterior_weights, likelihoods_sorted)
end
