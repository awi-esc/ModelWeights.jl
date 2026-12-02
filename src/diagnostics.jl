function activeDiagnostics(config::Dict{String,Number})
    return filter(k -> config[k] > 0, collect(keys(config)))
end


"""
    globalMeans(data::YAXArray)

Return a YAXArray with area-weighted global means for each model in `data`.

Missing data is accounted for in the area-weights.

# Arguments:

  - `data::YAXArray`: must have dimensions 'lon' and 'lat'.
"""
function globalMeans(data::YAXArray)
    throwErrorIfNotLonLat(data)
    latitudes = collect(lookup(data, :lat))

    spatial = [1, 2]
    other = filter(x -> !(x in spatial), 1:ndims(data))
    mask = falses(size(data)...)
    for I in CartesianIndices(axes(data)[other])
        indices = (:, :, I.I...)
        @views mask[indices...] .= ismissing.(@views data[indices...])
    end
    aw_mat = areaWeightMatrix(latitudes, Array(mask)) # is normalized, lon x lat
    # make sure that, if provided, units are identical across models
    units = get(data.properties, "units", nothing)
    if !isnothing(units) && length(unique(units)) != 1
        if any(x -> x != "degC" && x != "K", units)
            throw(
                ArgumentError(
                    "Data for all models must be defined in the same units to compute global mean! Only degC and K are converted into degC.",
                ),
            )
        end
        data = kelvinToCelsius(data)
    end

    temp = aw_mat .* Array(data)
    gms = dropdims(mapslices(x -> sum(skipmissing(x)), temp; dims = (1, 2)); dims = (1, 2))
    # if gms equals 0 this means that all values were missing, set them to NaN. don't set missing to NaN before, since
    # that would result in NaN as soon as a single entry is NaN.
    replace!(gms, 0 => NaN)
    return YAXArray(otherdims(data, (:lon, :lat)), Array(gms), deepcopy(data.properties))
end

# assume no missing values!
function globalMeansNoMissing(data::YAXArray)
    throwErrorIfNotLonLat(data)
    weights =
        areaWeightMatrix(lookup(data, :lat), Bool.(zeros(size(data, 1), size(data, 2))))

    units = get(data.properties, "units", nothing)
    if !isnothing(units) && length(unique(units)) != 1
        if any(x -> x != "degC" && x != "K", units)
            throw(ArgumentError("Data must have consistent units"))
        end
        data = kelvinToCelsius(data)
    end
    A = Array(data)
    # reshape weights for broadcasting WITHOUT allocation
    W = reshape(weights, size(weights)..., ntuple(_ -> 1, ndims(A)-2)...)
    gms = sum(A .* W; dims = (1, 2))
    return YAXArray(
        otherdims(data, (:lon, :lat)),
        dropdims(gms; dims = (1, 2)),
        deepcopy(data.properties),
    )
end

"""
# Arguments:

  - `data::AbstractArray`: dimensions: lon, lat, model
"""
function globalMeans(data::AbstractArray, latitudes::AbstractArray)
    mask = Bool.(mapslices(model -> ismissing.(model), data; dims = (1, 2)))
    aw_mat = areaWeightMatrix(latitudes, Array(mask)) # is normalized, lon x lat
    gms = mapslices(x -> sum(skipmissing(x)), aw_mat .* Array(data); dims = (1, 2))
    return dropdims(gms; dims = (1, 2))
end


"""
    anomalies(orig_data::YAXArray, ref_data::YAXArray)

Compute difference of `orig_data` and `ref_data`. Assumes that both are given in the same units.
"""
function anomalies(orig_data::YAXArray, ref_data::YAXArray)
    dimension = modelDim(orig_data)
    if !hasdim(ref_data, dimension)
        err_msg = "To compute anomalies, ref data must have same model dimension as data (found data: $dimension, found ref_data: $(dims(ref_data)))"
        throw(ArgumentError(err_msg))
    end
    dims_orig = Array(dims(orig_data, dimension))
    dims_ref = Array(dims(ref_data, dimension))
    l = length(dims_orig) - length(dims_ref)
    if l > 0
        throw(
            ArgumentError(
                "To compute anomalies, reference data must contain all models of original data!",
            ),
        )
    end
    # model dimensions must be identical
    indices = l < 0 ? findall(x -> x in dims_orig, dims_ref) : 1:length(dims_orig)
    if l < 0
        ref_data = indexModel(ref_data, (dimension,), indices)
    end
    if dims_orig != Array(dims(ref_data, dimension))
        throw(ArgumentError("Model dimensions do not have identical values!"))
    end
    # check units: must be ensured that the meta data is correct ....
    # units_orig = get(data.properties, "units", nothing)
    # units_ref = get(ref_data.properties, "units", nothing)
    # if !(isnothing(units_orig) || isnothing(units_ref)) && units_ref[indices] != units_orig
    #     @warn "Data and reference data are given in different units! NO ANOMALIES computed!"
    #     return nothing
    # end
    return YAXArray(
        orig_data.axes,
        Array(orig_data.data) .- Array(ref_data.data),
        orig_data.properties,
    )
end


function anomaliesGM(orig_data::YAXArray; ref_data::Union{YAXArray,Nothing} = nothing)
    gms = isnothing(ref_data) ? globalMeans(orig_data) : globalMeans(ref_data)
    return anomalies(orig_data, gms)
end


function standardDev(data::YAXArray, dimension::Symbol)
    throwErrorIfDimMissing(data, dimension)
    standard_devs = dropdims(stats.std(data, dims = dimension), dims = dimension)
    return YAXArray(
        otherdims(data, dimension),
        Array(standard_devs),
        deepcopy(data.properties),
    )
end


function climatology(data::YAXArray)
    throwErrorIfDimMissing(data, :time)
    return dropdims(stats.mean(data; dims = :time); dims = :time)
end



"""
    function gregoryECS(data_tas::YAXArray, data_rtmt::YAXArray)

Approximate a model's Equilibriate Climate Sensitivity (ECS) value using the Gregory method,
based on data from the 4xCO2 and piControl experiment.

# Arguments:

  - `data_tas::YAXArray`: timeseries of global means of tas anomalies wrt piControl experiment
    for 4xCO2 experiment. Must have dimension :model
  - `data_rtmt::YAXArray`: timeseries of global means of rtmt data for 4xCO2 experiment. Must
    have dimension :model
"""
function gregoryECS(data_tas::YAXArray, data_rtmt::YAXArray)
    models = dims(data_tas, :model)
    estimated_ecs = YAXArray((models,), zeros(length(models)))
    for m in models
        lr_model = lr.linregress(data_tas[model=At(m)].data, data_rtmt[model=At(m)].data)
        slope, bias = lr.coef(lr_model)
        estimated_ecs[model=At(m)] = (-1) * bias / (2*slope)
    end
    return estimated_ecs
end
