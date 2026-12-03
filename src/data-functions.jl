"""
    subsetModelData(data::YAXArray, shared_models::AbstractVector{<:AbstractString})

Return subset of `data` containing only data from models in `shared_models`.

Takes care of metadata. If shared_models contains a specific run of a model as well as that
model without any specific run, all runs of that model will be kept.

# Arguments

  - `data::YAXArray`: must have a dimension that contains 'member' or 'model'
  - `shared_models::AbstractVector{<:AbstractString}`: models, which can either be on level
    of models or members of models ('modelname#memberID[_grid]').
"""
function subsetModelData(data::YAXArray, shared_models::AbstractVector{<:AbstractString})
    if isempty(shared_models)
        @warn "Vector of models to subset data to is empty! Data is not filtered."
        return data
    end
    model_dims = modelDims(data)
    names = Array(dims(data, model_dims[1]))

    data_is_member = occursin("member", string(model_dims[1]))
    models = data_is_member ? modelsFromMemberIDs(names) : names

    indices_models = findall(m -> m in shared_models, models)
    indices_members = data_is_member ? findall(m -> m in shared_models, names) : Int[]
    indices = unique(sort(vcat(indices_models, indices_members)))

    isempty(indices) &&
        @warn "No shared models! Empty YAXArray without model/member dimension returned!"

    return !isempty(indices) ? indexModel(data, model_dims, indices) :
           initYAX(otherdims(data, model_dims...))
end

"""
    subsetModelData!(dm::DataMap; level::Symbol=:member)

Subset all entries of `dm` in place to the models (level=:model) or members (level=:member)
shared across all entries.

If no models/members are shared across entries, `dm` is unchanged.

# Keywords

  - `level::Symbol=:member`: one of :model, :member
"""
function subsetModelData!(dm::DataMap; level::Symbol = :member)
    shared_models = sharedModels(dm, level)
    if isempty(shared_models)
        @warn "no shared models in input datamap!"
        return dm
    end
    for (id, data) in dm
        dm[id] = subsetModelData(data, shared_models)
    end
    return dm
end

"""
    subsetModelData(dm::DataMap; kwargs...)

Return a new DataMap with entries in dm at keys `ids` subset to level `level`.

See also [`subsetModelData!`](@ref) and  [`subsetModelData`](@ref).

# Keywords

  - `level::Symbol=:member`:
  - `ids::AbstractVector{<:AbstractString}=collect(keys(dm))`:
"""
function subsetModelData(
    dm::DataMap;
    level::Symbol = :member,
    ids::AbstractVector{<:AbstractString} = collect(keys(dm)),
)
    data_ids = collect(keys(dm))
    valid_ids = filter(x -> x in ids, data_ids)
    isempty(valid_ids) && throw(
        ArgumentError(
            "None of the given ids ($ids) is a key in given DataMap ($(collect(keys(dm)))!",
        ),
    )

    invalid_ids = filter(x -> !(x in data_ids), ids)
    !isempty(invalid_ids) &&
        @warn "These given ids were ignored, since they are no keys in `dm`: $(invalid_ids)"
    return subsetModelData!(DataMap(id => dm[id] for id in valid_ids); level)
end


sharedModels(data::DataMap, ::LevMember) = sharedLevelMembers(data)
sharedModels(data::DataMap, ::LevModel) = sharedLevelModels(data)
sharedModels(::DataMap, ::LevNone) =
    throw(ArgumentError(":none is not a valid level, expects :model or :member."))
sharedModels(data::DataMap, level::Symbol) = sharedModels(data, toLevel(level))

_modelKey(meta::AbstractMeta, ::LevModel) = meta.model
_modelKey(meta::ModelMeta, ::LevMember) = meta.member_id

function sharedModelsFromMeta(
    meta_data::Vector{Vector{ModelMeta}},
    level::Union{LevMember,LevModel},
)
    models_per_dataset = Vector{Set{String}}(undef, length(meta_data))
    @inbounds for (i, meta_data_files) in pairs(meta_data)
        models = Set{String}()
        @inbounds for meta in meta_data_files
            push!(models, _modelKey(meta, level))
        end
        models_per_dataset[i] = models
    end
    return collect(reduce(intersect, models_per_dataset))
end

"""
    alignPhysics(data::YAXArray, members::Vector{String})

Return new YAXArray with the models retained from `data` that share the same physics as
the respective model's members in `members`.

All other models that are in `data` but for which no member is specified in `members` are
also retained.

# Arguments

  - `data::YAXArray`:
  - `members::Vector{String}`:
"""
function alignPhysics(data::YAXArray, members::AbstractVector{String})
    members_data = lookup(data, :member)
    members_kept = Vector{String}()
    for model in modelsFromMemberIDs(members_data; uniq = true)
        allowed_members = filter(m -> startswith(m, model * MODEL_MEMBER_DELIM), members)
        allowed_physics = physicsFromMember.(allowed_members)

        members_data_model =
            filter(x -> startswith(x, model * MODEL_MEMBER_DELIM), members_data)
        physics = physicsFromMember.(members_data_model)
        indices_keep = map(x -> x in allowed_physics, physics)
        if sum(indices_keep) != 0
            push!(members_kept, members_data_model[indices_keep]...)
        end
    end
    return subsetModelData(data, members_kept)
end


"""
    summarizeMembers(data::YAXArray; fn::Function=stats.mean)

For each model compute a summary statistic (default: mean) across all its members.

The returned YAXArray has dimension 'model'.

# Arguments

  - `data::YAXArray`: must have dimension 'member'

# Keywords

  - `fn::Function=stats.mean`: Function to be applied on data
"""
function summarizeMembers(data::YAXArray; fn::Function = stats.mean)
    df = if hasdim(data, :member)
        summarizeMembersVector(data; fn)
    elseif hasdim(data, :member1) && hasdim(data, :member2)
        summarizeMembersMatrix(data, true; fn)
    elseif !(hasdim(data, :model) || (hasdim(data, :model1) && hasdim(data, :model2)))
        throw(
            ArgumentError(
                "Data must have dimension :member or :member1 and :member2. Found: $(dims(data))",
            ),
        )
    else
        data
    end
    return df
end


"""
    summarizeMembers(
        data::AbstractArray, dim::Int, members::AbstractArray{String};
        fn::Function=stats.mean
    )

For each model compute a summary statistic (default: mean) across all its members.

Return Array summarized in model dimension.

# Arguments

  - `data::AbstractArray`: must have dimension 'member' and at least one other arbitrary
    dimension
  - `dim::Int`: index of member dimension
  - `members::AbstractArray{String}`: names of members corresponding to member dimension in
    `data`.

# Keywords

  - `fn::Function=stats.mean`: Function to be applied on `data`
"""
function summarizeMembers(
    data::AbstractArray,
    dim::Int,
    members::AbstractArray{String};
    fn::Function = stats.mean,
)
    models_all = membersToModels(members)
    models_uniq = unique(models_all)
    n_models = length(models_uniq)
    # save indices for each model
    model_indices = Dict{String,Vector{Int}}()
    for (i, m) in pairs(models_all) # pairs maps from indices to entries
        get!(model_indices, m, Vector{Int}())
        push!(model_indices[m], i)
    end
    T = eltype(data)
    summarized_data_all = Vector{AbstractArray{T}}(undef, n_models)
    for (i, m) in enumerate(models_uniq)
        dat = selectdim(data, dim, model_indices[m])
        summarized = fn(dat; dims = (dim,))
        summarized_data_all[i] = selectdim(summarized, dim, 1)
    end
    n_dims = length(size(data))
    summarized_data = cat(summarized_data_all..., dims = n_dims)
    if n_dims > 1
        indices = Array(1:n_dims)
        indices[end] = dim
        indices[dim] = n_dims
        summarized_data = permutedims(summarized_data, Tuple(indices))
    end
    return summarized_data
end

"""
    summarizeMembers!(data::DataMap; fn::Function=stats.mean)

Set values for every dataset in `data` to the average across all members of each model.

# Arguments

  - `data::DataMap`:

# Keywords

  - `fn::Function=stats.mean`
"""
function summarizeMembers!(data::DataMap; fn::Function = stats.mean)
    for (k, ds) in data
        if hasdim(ds, :member)
            @info "summarize ensemble members for $k"
            data[k] = summarizeMembers(ds; fn)
        end
    end
    return nothing
end

"""
    summarizeMembers(data::DataMap; fn::Function=stats.mean)

Return new DataMap containing every dataset in `data` summarized by applying `fn`
(default: mean) to all members of each model.
"""
function summarizeMembers(data::DataMap; fn::Function = stats.mean)
    df = DataMap()
    for (k, ds) in data
        if hasdim(ds, :member)
            @info "summarize ensemble members for $k"
            df[k] = summarizeMembers(ds; fn)
        end
    end
    return df
end


"""
    summarizeMembersVector(data::YAXArray; fn::Function=stats.mean)

For each model compute a summary statistic (default: mean) across all its members.

The returned YAXArray has dimension `model` (instead of `member`).

# Arguments

  - `data::YAXArray`: YAXArray; must have dimension 'member' and at least one other arbitrary
    dimension

# Keywords

  - `fn::Function=stats.mean`: Function to be applied on data
"""
function summarizeMembersVector(data::YAXArray; fn::Function = stats.mean)
    throwErrorIfDimMissing(data, :member)
    data = setLookupsFromMemberToModel(data, [:member])
    models = Array(dims(data, :model))
    models_uniq = unique(models)
    n_models = length(models_uniq)
    # save indices for each model
    model_indices = Dict{String,Vector{Int}}()
    for (i, m) in pairs(models)
        get!(model_indices, m, Vector{Int}())
        push!(model_indices[m], i)
    end
    summarized_data_all = Vector{YAXArray}(undef, n_models)

    idx_model = indexDim(data, :model)
    for (i, m) in enumerate(models_uniq)
        # @info "$m (i=$i)"
        #dat = data[model = model_indices[m]]
        dat = selectdim(data, idx_model, model_indices[m]) # this is more than 2x better in terms of allocations

        summarized = fn(dat; dims = (:model,))[model=At("combined")]
        #summarized = selectdim(fn(dat; dims = (:model,)), idx_model, 1)

        meta = subsetMeta(deepcopy(data.properties), model_indices[m]; simplify = true)
        summarized_data_all[i] = YAXArray(dims(summarized), Array(summarized), meta)
    end
    summarized_data =
        combineModelsFromMultipleFiles(summarized_data_all; model_names = models_uniq)
    return summarized_data
end


"""
    summarizeMembersMatrix(data::YAXArray, updateMeta::Bool; fn::Function=stats.mean)

Compute the average across all members of each model for each given variable for model to
model data, e.g. distances between model pairs.

# Arguments

  - `data::YAXArray`: with at least dimensions 'member1', 'member2'
  - `updateMeta::Bool`: set true if the vectors in the metadata refer to different models.
    Set to false if vectors refer to different variables for instance.

# Keywords

  - `fn::Function=stats.mean`
"""
function summarizeMembersMatrix(data::YAXArray, updateMeta::Bool; fn::Function = stats.mean)
    throwErrorIfDimMissing(data, [:member1, :member2])
    data = setLookupsFromMemberToModel(data, [:member1, :member2])
    models_all = collect(dims(data, :model1))
    models = unique(models_all)
    other_dims = otherdims(data, (:model1, :model2))
    mat = YAXArray(
        (Dim{:model1}(models), Dim{:model2}(models), other_dims...),
        zeros(length(models), length(models), length.(other_dims)...),
        deepcopy(data.properties),
    )
    for (i, m1) in enumerate(models[1:(end-1)])
        for m2 in models[(i+1):end]
            indices1 = findall(x -> x == m1, models_all)
            indices2 = findall(x -> x == m2, models_all)
            slice = data[model1=indices1, model2=indices2]
            summarized = fn(slice, dims = (:model1, :model2))[
                model1=At("combined"),
                model2=At("combined"),
            ]

            mat[model1=At(m1), model2=At(m2)] =
                isempty(other_dims) ? Array(summarized)[1] : summarized
            # build up symmetric matrix
            mat[model1=At(m2), model2=At(m1)] =
                isempty(other_dims) ? Array(summarized)[1] : summarized
        end
    end
    return mat
    # TODO: check metadata update!
    # meta = updateMeta ? updateGroupedDataMetadata(data.properties, grouped) : data.properties
    # combined = rebuild(combined; metadata = meta)
    # l = DD.Lookups.Categorical(sort(models); order = DD.Lookups.ForwardOrdered())
    # combined = combined[model1=At(sort(models)), model2=At(sort(models))]
    # combined = DD.Lookups.set(combined, model1 = l, model2 = l)
    # return combined
end

function addMasks!(datamap::DataMap, id_orog_data::String)
    orog_data = datamap[id_orog_data]
    datamap["mask_land"] = getMask(orog_data; mask_out_land = false)
    datamap["mask_ocean"] = getMask(orog_data; mask_out_land = true)
    return nothing
end

function filterOutModels(data::YAXArray, excluded_models::Vector{String})
    throwErrorIfDimMissing(data, [:model, :member]; include = :any)
    model_dim = modelDim(data)
    models = lookup(data, model_dim)
    indices_ok = findall(
        x ->
            !(x in excluded_models) &&
            !(split(x, MODEL_MEMBER_DELIM)[1] in excluded_models),
        models,
    )
    return model_dim == :model ? data[model=indices_ok] : data[member=indices_ok]
end

function listModels(data::YAXArray)
    model_dim = modelDim(data)
    if model_dim == :member
        models = modelsFromMemberIDs(data; uniq = false)
        members = membersFromMemberIDs(data)
    else
        models = lookup(data, model_dim)
        members = fill("", length(models))
    end
    return DataFrame(model = collect(models), run = members)
end

### ----------------------------------------------------------------------------------------
###                                LOADING DATA
### ----------------------------------------------------------------------------------------
"""
    loadPreprocData(
        meta_data::Vector{T};
        constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}} = (start_year = typemin(Int), end_year = typemax(Int)),
        is_cmip::Bool = true,
        sorted::Bool = true,
        meta_info::Union{Dict{String, String}, Nothing} = nothing,
        model_times::Bool = false
    )

Return a YAXArray containing the data loaded based on `meta_data`.

Which variable is loaded is inferred from `meta_data`, or if `meta_info` has key 'variable',
the respective value is used.
"""
function loadPreprocData(
    meta_data::Vector{T};
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    is_cmip::Bool = true,
    sorted::Bool = true,
    meta_info::Union{Dict{String,String},Nothing} = nothing,
    model_times::Bool = false,
) where {T<:AbstractMeta}
    data = YAXArray[]
    model_names = String[]
    new_dim = is_cmip ? :member : :model

    # iterate over meta data for each file
    @inbounds for (i, meta) in enumerate(meta_data)
        @debug "processing file $(meta.path) ..."
        ds = open_dataset(meta.path)
        #clim_var = !isnothing(meta_info) ? get(meta_info, "variable", meta.variable) : meta.variable
        ds_var = try
            ds[Symbol(meta.variable)]
        catch e
            if e isa KeyError
                throw(ArgumentError("Variable $(meta.variable) not found in $(meta.path)!"))
            else
                rethrow()
            end
        end
        # if clim_var == "amoc"
        #     ds_var = ds["msftmz"]
        # end
        # apply timeseries constraint
        dimension_names = dimNames(ds_var)

        ndim = length(dimension_names)
        dimensions = Vector(undef, ndim)
        for (idx_dim, d) in enumerate(dimension_names)
            if d != :time
                # if d in ["bnds", "string21", "time"]
                #     continue
                # end
                dimensions[idx_dim] = Dim{d}(Array(dims(ds_var, d)))
                #dimensions[idx_dim] = Dim{Symbol(d)}(collect(ds_var[d][:]))
            end
        end

        exclude_file = false
        if :time in dimension_names
            times = [DateTime(Dates.year(x), Dates.month(x)) for x in lookup(ds_var, :time)]
            #add meta data for time (necessary?)
            # time_meta = Dict{String, Any}()
            # props["time-meta"] = time_meta
            # for t in (:year, :month)
            #     if hasproperty(ds, t)
            #         var = ds[t]
            #         for (k,v) in var.properties
            #             props["time-meta"][k] = v
            #         end
            #     end
            # end
            indices_time = indicesTimeseries(times, constraint_ts)
            if isempty(indices_time)
                exclude_file = true
            else
                idx_time = findfirst(==(:time), dimension_names)
                indices = ntuple(
                    i -> i == idx_time ? indices_time : Colon(),
                    length(dimension_names),
                )
                ds_var = ds_var[indices...]
                dimensions[idx_time] = Dim{:time}(collect(times[indices_time]))
            end
        end
        #TODO: This is apparently not used!!!! (and super slow)
        # fv = get(props, "_FillValue", missing)
        # ds_var = map(x -> x == fv  ? missing : x, ds_var)
        # raw = Array(ds_var)
        # if haskey(props, "_FillValue")
        #     fv = props["_FillValue"]
        #     #raw = Array(ds_var)
        #     Td = eltype(raw)
        #     ds_var_out = Array{Union{Missing, Td}}(undef, size(raw))
        #     @inbounds for i in eachindex(raw)
        #         x = raw[i]
        #         ds_var_out[i] = isequal(x, fv) ? missing : x
        #     end
        #     raw = ds_var_out
        # end
        if !exclude_file
            props = copy(ds_var.properties) # metadata just for this file!
            fv = get(props, "_FillValue", nothing)
            #@info "FillValue: $fv"
            if !isnothing(fv)
                ds_var = replaceFillValues(ds_var, fv)
            end
            # TODO: double check this:
            # if meta.variable == "msftmz"
            #     sector = get(ds, "sector", nothing)
            #     if !isnothing(sector)
            #         merge!(props, sector.properties)
            #     end
            # end
            props["path"] = meta.path
            if hasfield(T, :mip)
                props["mip_era"] = meta.mip
            end
            # fixModelNameInconsistenciesCMIP returns member name
            push!(
                model_names,
                is_cmip ? fixModelNameInconsistenciesCMIP(ds.properties, meta) :
                String(meta.model),
            )
            push!(data, YAXArray(Tuple(dimensions), allowmissing(Array(ds_var)), props))
        end
    end
    return isempty(data) ? nothing :
           # TODO: check if combining from multiple files is possible (e.g. not possible if models are not defined on the same grid)
           # in that case add a single entry in the DataMap for every file
           combineModelsFromMultipleFiles(
        data;
        model_names,
        new_dim,
        sorted,
        meta = meta_info,
        model_times,
    )
end


# """
#     replaceFillValues!(data::YAXArray)

# Replace fill values (defined in `data.properties["_FillValue"]`) with `missing` in-place.
# """
# function replaceFillValues!(data::YAXArray, fill_val::T) where T <:Real
#     # if isnothing(fill_val)
#     #     fill_val = get(data.properties, "_FillValue", nothing)
#     #     if isnothing(fill_val)
#     #         throw(ArgumentError("no fill value provided and _FillValue not in metadata."))
#     #     end
#     # end
#     data.data[data.data .== fill_val] .= missing
#     return nothing
# end

function replaceFillValues(data::YAXArray, fill_val::T) where {T<:Real}
    arr = Array(data.data)  # materialize from disk first
    arr = Array{Union{Missing,eltype(arr)}}(arr)  # widen type to allow missing
    # Note: logical indexing (arr[arr .== fill_val] .= missing) errors for 0-dimensional
    # arrays (e.g. a scalar timeseries value); broadcasting handles all dimensionalities.
    arr .= ifelse.(arr .== fill_val, missing, arr)
    return YAXArray(data.axes, arr, deepcopy(data.properties))
end

function checkInput(
    all_paths::Vector{T},
    ids::Vector{String};
    meta_data::Vector{Dict{String,String}} = Dict{String,String}[],
) where {T}
    if !absent(meta_data) && (length(all_paths) != length(meta_data))
        throw(
            ArgumentError(
                "size of paths vector and meta data must be equal. Found: paths: $(length(all_paths)), meta_data: $(length(meta_data))",
            ),
        )
    end
    np, ni = length.([all_paths, ids])
    if np != ni
        throw(
            ArgumentError(
                "'all_paths' and 'ids' must have the same length, found: ($(length(all_paths)) vs. $(length(ids))).",
            ),
        )
    end
end

function _previewDataMapCore(
    meta_data::Vector{Vector{T}},
    ids::AbstractArray{String},
) where {T<:AbstractMeta}
    preview_map = PreviewMap()
    for i in eachindex(ids)
        if !isempty(meta_data[i])
            id = ids[i]
            if haskey(preview_map, id) # concatenate
                preview_map[id] = vcat(preview_map[id], meta_data[i])
            else
                preview_map[id] = meta_data[i]
            end
        end
    end
    return preview_map
end

function _loadDataMapCore(
    meta_data_per_dataset::Vector{Vector{T}},
    ids::Vector{String};
    is_cmip::Bool = true,
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    sorted::Bool = true,
    model_times::Bool = false,
    warn_if_empty::Bool = true,
    #meta_info::Vector{Dict{String, String}} = Dict{String, String}[]
) where {T<:AbstractMeta}
    # TODO: handle meta info
    data = Vector{YAXArray}(undef, length(meta_data_per_dataset))
    indices_found = Int[]
    for (i, meta_data) in enumerate(meta_data_per_dataset)
        df = loadPreprocData(meta_data; constraint_ts, is_cmip, sorted, model_times) #, meta_info = meta_info
        if !isnothing(df)
            data[i] = df
            push!(indices_found, i)
        end
    end
    data = data[indices_found]
    ids_filtered = ids[indices_found]
    isempty(data) && warn_if_empty && @warn "No Data found!"
    return defineDataMap(data, ids_filtered)
end

# applyLevel is only applicable to model data, not observatoinal data and whenever the
# level is set to :none, nothing should happen, neither for model data
function _applyLevel!(
    meta_data_per_dataset::AbstractVector{<:AbstractVector{ModelMeta}},
    level::Union{LevMember,LevModel},
)
    # either contains models or members, depending on level:
    shared = sharedModelsFromMeta(meta_data_per_dataset, level)
    for (i, meta_files) in enumerate(meta_data_per_dataset)
        mask = [_modelKey(meta, level) in shared for meta in meta_files]
        meta_data_per_dataset[i] = meta_files[mask]
    end
    return nothing
end

_applyLevel!(m::AbstractVector{<:AbstractVector{<:AbstractMeta}}, ::AbstractLevel) = nothing


function _applyConstraint!(
    meta_data_per_dataset::AbstractVector{<:AbstractVector{<:AbstractMeta}},
    constraint::AbstractConstraint,
)
    for (i, meta_files) in enumerate(meta_data_per_dataset)
        mask = [isRetained(meta, constraint) for meta in meta_files]
        meta_data_per_dataset[i] = meta_files[mask]
    end
    return nothing
end


function _overlapsTS(
    meta::ModelMeta,
    constr_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}},
)
    # timerange given as string, e.g. 185001-185012
    isnothing(meta.timerange) && return true # keep if no timerange given
    start_file = parse(Int, meta.timerange[1:4])
    end_file = parse(Int, split(meta.timerange, "-")[2][1:4])
    s, e = constr_ts.start_year, constr_ts.end_year
    # file start must be before or at end date and file end must be after or at start date
    return start_file <= e && end_file >= s
end

"""
    _applyConstraintTS!(
        meta_data_per_dataset::AbstractVector{<:AbstractVector{ModelMeta}},
        constr_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}},
        ::CMIPFormat,
    )

Keep metadata that falls into time period between start and end year in `constr_ts`.

If metadata does not specify a timerange, it is kept, too.
"""
function _applyConstraintTS!(
    meta_data_per_dataset::AbstractVector{<:AbstractVector{ModelMeta}},
    constr_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}},
    ::CMIPFormat,
)
    # check if valid constraint
    constr_ts.end_year < constr_ts.start_year &&
        throw(ArgumentError("End of timeseries constraint must be after start!"))
    for meta_files in meta_data_per_dataset
        filter!(m -> _overlapsTS(m, constr_ts), meta_files)
    end
    return nothing
end

# timeseries constraint should just be applied to CMIP timeseries data
_applyConstraintTS!(meta, constr_ts, ::AbstractFnFormat) = nothing



"""
    loadDataFromESMValToolRecipes(path_data::String, path_recipes::String; kwargs...)

Load the data specified in ESMValTool recipes at `path_recipes` (path to directory with
multiple recipes or path to recipe file) and stored at `path_data`.

Return a NamedTuple where .models contains the model data, and .obs the observational data.

# Arguments

  - `path_data::String`: top level directory were data is stored.
  - `path_recipes::String`: path to directory were ESMValTool recipes are stored or path to
    a single recipe; the recipes must be the versions in the run folder generated by ESMValTool
    named  RECIPENAME_filled.yml.

# Keywords

  - `recipe_per_var::Bool=true`: if true, there is a subdirectory in `path_data` for every
    climate variable to be loaded that contains the variables name in its name, e.g.
    `recipe_cmip5_historical_tas`. Otherwise, `path_data` must contain a subdirectory named
    `preproc`.
  - `constraint::Dict{Symbol, <:AbstractArray{String}}`: dictionary with data constraints;
    for options see [the documentation](@ref constraint-options)
  - `constraint_obs::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}()`:
    dictionary with constraints for observational data; for options see
    [the documentation](@ref constraint-obs-options)
  - `constraint_ts::NamedTuple{(:start_year, :end_year)}`: by default, no filtering is done.
  - `level::Symbol=:none`: one of :model, :member, :none.
  - `filename_format::Symbol = :esmvaltool`:
  - `sorted::Bool=true`: if true, the data is sorted alphabetically wrt model names.
  - `model_times::Bool=false`: if true, the given time is not assumed to refer to actual
    times.
"""
function loadDataFromESMValToolRecipes(
    path_data::String,
    path_recipes::String;
    recipe_per_var::Bool = true,
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_obs::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
)
    _checkDataStructure(path_data, recipe_per_var)
    esmvt_meta_data = metaDataFromESMValToolRecipes(path_recipes; constraint)
    paths_to_files = resolvePathsFromMetaData.(
        esmvt_meta_data,
        path_data,
        recipe_per_var;
        base_subdirs = get(constraint, :base_subdirs, String[]),
    )
    level_resolved = toLevel(level)
    fn_format = toFF(filename_format)
    constr_models, constr_obs = Constraint(constraint), ConstraintObs(constraint_obs)
    meta_models = _getFilteredMetaData(
        paths_to_files,
        fn_format,
        constr_models,
        constraint_ts,
        level_resolved,
    )
    meta_obs = _getFilteredMetaData(
        paths_to_files,
        fn_format,
        constr_obs,
        constraint_ts,
        level_resolved,
    )
    ids = getfield.(esmvt_meta_data, :id)
    dm_models = _loadDataMapCore(
        meta_models,
        ids;
        is_cmip = true,
        constraint_ts,
        sorted,
        model_times,
        warn_if_empty = false,
        #meta_info = metadataToDict.(esmvt_meta_data)
    )
    dm_obs = _loadDataMapCore(
        meta_obs,
        ids;
        is_cmip = false,
        constraint_ts,
        sorted,
        model_times,
        warn_if_empty = false,
        #meta_info = metadataToDict.(esmvt_meta_data)
    )
    isempty(dm_models) && isempty(dm_obs) && @warn "No Data found!"
    return (models = dm_models, obs = dm_obs)
end

"""
    loadDataFromESMValToolRecipes(path_output_dir; kwargs...)

Load data from ESMValTool recipe to whose output dir `path_output_dir` points at.

See [`loadDataFromESMValToolRecipes`](@ref)
"""
function loadDataFromESMValToolRecipes(
    path_output_dir::String;
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_obs::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
)
    path_run_dir = joinpath(path_output_dir, "run")
    path_recipe =
        filter(f -> endswith(f, "_filled.yml"), readdir(path_run_dir; join = true))[1]
    return loadDataFromESMValToolRecipes(
        path_output_dir,
        path_recipe;
        recipe_per_var = false,
        constraint,
        constraint_obs,
        constraint_ts,
        level,
        filename_format,
        sorted,
        model_times,
    )
end

function loadDataFromYAML(
    path_config::String;
    constraint::Dict{String,<:AbstractArray{String}} = Dict{String,Vector{String}}(),
    constraint_obs::Dict{String,<:AbstractArray{String}} = Dict{String,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
)
    loadDataFromYAML(
        YAML.load_file(path_config);
        constraint,
        constraint_obs,
        constraint_ts,
        level,
        filename_format,
        sorted,
        model_times,
    )
end

"""
    loadDataFromYAML(yaml_content::Dict; kwargs...)

Return a Namedtuple where .models contains the model data and .obs the observational data,
loaded from the specifications in `yaml_content`, and constraint by values in `constraint`.
"""
function loadDataFromYAML(
    yaml_content::Dict;
    constraint::Dict{String,<:AbstractArray{String}} = Dict{String,Vector{String}}(),
    constraint_obs::Dict{String,<:AbstractArray{String}} = Dict{String,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
)
    fn_format = toFF(filename_format)
    fn_err(x) = throw(ArgumentError("$(x) must be provided in config yaml file!"))
    datasets = get(() -> fn_err("datasets"), yaml_content, "datasets")
    base_path = get(() -> fn_err("base_path_data"), yaml_content, "base_path_data")

    all_ids = String[]
    all_meta_models = []
    all_meta_obs = []
    for (_, ds) in enumerate(datasets)
        dir_per_var = get(ds, "dir_per_var", true)
        path_data = joinpath(base_path, get(() -> fn_err("base_dir"), ds, "base_dir"))
        _checkDataStructure(path_data, dir_per_var)
        # merge - constraint has precedence over constraints defined for individual
        # datasets in the config file
        ds_constraint = get(ds, "subset", Dict())
        if !isempty(constraint)
            warn_duplicates = "identical subset keys: arg constraint has precedence over constraint in yaml file!"
            ds_constraint = joinDicts(ds_constraint, constraint; warn_msg = warn_duplicates)
        end
        # TODO: constraint_ts now just possible via argument, not inside yaml, should be done here also for timeseries constraints
        esmvt_meta_data = metaDataFromYAML(ds)
        paths = resolvePathsFromMetaData.(
            esmvt_meta_data,
            path_data,
            dir_per_var;
            base_subdirs = get(constraint, "base_subdirs", String[]),
        )
        ds_level =
            level == :none ? Symbol(get(ds_constraint, "level_shared", "none")) : level
        # argument has precedence over what is in config file
        level_resolved = toLevel(ds_level)
        meta_models = _getFilteredMetaData(
            paths,
            fn_format,
            Constraint(ds_constraint),
            constraint_ts,
            level_resolved,
        )
        # TODO: also allow a per-dataset subset as done for model data above
        meta_obs = _getFilteredMetaData(
            paths,
            fn_format,
            ConstraintObs(constraint_obs),
            constraint_ts,
            level_resolved,
        )
        push!(all_meta_models, meta_models)
        push!(all_meta_obs, meta_obs)
        append!(all_ids, getfield.(esmvt_meta_data, :id))
    end
    meta_models = vcat(all_meta_models...)
    meta_obs = vcat(all_meta_obs...)
    dm_models = _loadDataMapCore(
        meta_models,
        all_ids;
        is_cmip = true,
        constraint_ts,
        sorted,
        model_times,
    )
    dm_obs = _loadDataMapCore(
        meta_obs,
        all_ids;
        is_cmip = false,
        constraint_ts,
        sorted,
        model_times,
    )
    # apply level across all datasets
    level != :none && subsetModelData!(dm_models; level = level)
    return (models = dm_models, obs = dm_obs)
end


# # Loading data directly from given directories
# function previewDataMap(
#     paths_data_dirs::Vector{String},
#     id::String;
#     constraint::Dict{Symbol, <:AbstractArray{String}} = Dict{Symbol, Vector{String}}(),
#     constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}} = (start_year = typemin(Int), end_year = typemax(Int)),
#     filename_format::Symbol = :cmip
# )
#     meta_data = _prepareMetaData(
#         paths_data_dirs; constraint, constraint_ts, level = :none, filename_format
#     )
#     is_constraint_ts = constraint_ts.start_year != typemin(Int) || constraint_ts.end_year != typemax(Int)
#     if filename_format != :cmip && is_constraint_ts
#         @info "Timeseries constraint not applied for preview when filename format is not :cmip!"
#     end
#     _previewDataMapCore(meta_data, fill(id, length(meta_data)))
# end


# function previewDataMap(
#     paths_data_dirs::Union{Vector{String}, Vector{Vector{String}}},
#     data_ids::Vector{String};
#     constraint::Dict{Symbol, <:AbstractArray{String}} = Dict{Symbol, Vector{String}}(),
#     constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}} = (start_year = typemin(Int), end_year = typemax(Int)),
#     level::Symbol = :none,
#     filename_format::Symbol = :cmip
# )
#     if length(paths_data_dirs) != length(data_ids)
#         throw(ArgumentError("'all_paths' and 'ids' must have the same length!"))
#     end
#     meta_data = _prepareMetaData(
#         paths_data_dirs; constraint, constraint_ts, level, filename_format
#     )
#     is_constraint_ts = constraint_ts.start_year != typemin(Int) || constraint_ts.end_year != typemax(Int)
#     if filename_format != :cmip && is_constraint_ts
#         @info "Timeseries constraint not applied for preview when filename format is not :cmip!"
#     end
#     _previewDataMapCore(meta_data, data_ids)
# end


"""
    defineDataMap(paths::Vector{String}, id::String; kwargs...)

Return DataMap with entry `id` with the data (model or observations depending on
`filename_format`) from all .nc files in all directories in `paths`, possibly constraint by
`constraint` and `constraint_ts`.

# Arguments

  - `paths::Vector{String}`: paths to directories that contain .nc files with data to be
    loaded for single dataset with name `id`
  - `id::String`: refers to single dataset for which data is loaded from all `paths`

# Keywords

  - `constraint::Dict{Symbol, <:AbstractArray{String}}`:
  - `constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}}`:
  - `level::Symbol`:
  - `is_cmip::Bool`:
  - `filename_format::Symbol`:
  - `sorted::Bool`:
  - `model_times::Bool`:
  - `one_entry_per_file::Bool`:
  - `supplementary_var::String`:
"""
function defineDataMap(
    paths::Vector{String},
    id::String;
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
    one_entry_per_file::Bool = false,
    supplementary_var::String = "",
    #meta_info::Dict{String, String} = Dict{String, String}()
)
    # _prepareMetaData returns a Vector{Vector{ModelMeta}} where each top level entry will
    # be one entry in the DataMap (here it always returns a 1-D array, so one entry in the
    # DataMap)
    meta_data = _prepareMetaData(
        paths;
        constraint = is_cmip ? Constraint(constraint) : ConstraintObs(constraint),
        constraint_ts,
        level,
        filename_format,
    )
    if one_entry_per_file
        n = length(meta_data[1])
        ids = Vector{String}(undef, n)
        new_meta = Vector{Vector{ModelMeta}}(undef, n)
        for (i, meta) in enumerate(meta_data[1])
            ids[i] = "$(meta.model)_$id" # TODO: check for observational data!
            meta_updated =
                isempty(supplementary_var) ? meta :
                copy(meta; variable = SubString(supplementary_var)) # MetaData expects a SubString for :variable
            new_meta[i] = [meta_updated]
        end
        dm = _loadDataMapCore(new_meta, ids; constraint_ts, is_cmip, sorted, model_times)#meta_info
    else
        dm = _loadDataMapCore(meta_data, [id]; constraint_ts, is_cmip, sorted, model_times)#meta_info
    end
    return dm
end

function previewDataMap(
    paths::Vector{String},
    id::String;
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :cmip,
    return_meta_data::Bool = false,
)
    meta_data = _prepareMetaData(
        paths;
        constraint = is_cmip ? Constraint(constraint) : ConstraintObs(constraint),
        constraint_ts,
        level,
        filename_format,
    )
    return return_meta_data ? meta_data : _previewDataMapCore(meta_data, [id])
end

"""
    defineDataMap(path::String, id::String; kwargs...)

# Arguments

  - `path::String`: path to directory that contains .nc files with data to be loaded for
    single dataset
  - `id::String`: refers to single dataset for which data is loaded from all `paths`

# Keywords

  - `constraint::Dict{Symbol, <:AbstractArray{String}}`:
  - `constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}}`:
  - `level::Symbol=:none`:
  - `is_cmip::Bool=true`:
  - `filename_format::Symbol=:esmvaltool`:
  - `sorted::Bool=true`:
  - `model_times::Bool=false`:
  - `one_entry_per_file::Bool=false`:
  - `supplementary_var::String=""`:
"""
function defineDataMap(
    path::String,
    id::String;
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
    one_entry_per_file::Bool = false,
    supplementary_var::String = "",
)
    defineDataMap(
        [path],
        id;
        constraint,
        constraint_ts,
        level,
        is_cmip,
        filename_format,
        sorted,
        model_times,
        one_entry_per_file,
        supplementary_var,
    )
end

function previewDataMap(
    path::String,
    id::String;
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :cmip,
    return_meta_data::Bool = false,
)
    meta_data = _prepareMetaData(
        [path];
        constraint = is_cmip ? Constraint(constraint) : ConstraintObs(constraint),
        constraint_ts,
        level,
        filename_format,
    )
    return return_meta_data ? meta_data : _previewDataMapCore(meta_data, [id])
end



"""
    defineDataMap(
        paths::Union{Vector{String},Vector{Vector{String}}}, ids::Vector{String};
        kwargs...
    )

# Arguments

  - `paths::Union{Vector{String}, Vector{Vector{String}}}`: each entry is a path to a single
    dataset (corresponding to entry in `ids`) or each entry refers to multiple datasets, i.e.
    each entry contains the paths to the directories that contain the .nc files with the data
    to be loaded for the respective dataset in `ids`.
  - `ids::Vector{String}`: each entry refers to a dataset for which data is loaded from all
    entries in corresponding entry in `paths`.

# Keywords

  - `constraint::Dict{Symbol,<:AbstractArray{String}}=Dict{Symbol,Vector{String}}()`:
  - `constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}}`:
  - `level::Symbol=:none`:
  - `is_cmip::Bool=true`:
  - `filename_format::Symbol=:esmvaltool`:
  - `sorted::Bool=true`:
  - `model_times::Bool=false`:
"""
function defineDataMap(
    paths::Union{Vector{String},Vector{Vector{String}}},
    ids::Vector{String};
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :esmvaltool,
    sorted::Bool = true,
    model_times::Bool = false,
)
    meta_data = _prepareMetaData(
        paths,
        ids;
        constraint = is_cmip ? Constraint(constraint) : ConstraintObs(constraint),
        constraint_ts,
        level,
        filename_format,
    )
    _loadDataMapCore(meta_data, ids; constraint_ts, is_cmip, sorted, model_times)
end

function previewDataMap(
    paths::Union{Vector{String},Vector{Vector{String}}},
    ids::Vector{String};
    constraint::Dict{Symbol,<:AbstractArray{String}} = Dict{Symbol,Vector{String}}(),
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    is_cmip::Bool = true,
    filename_format::Symbol = :cmip,
    return_meta_data::Bool = false,
)
    meta_data = _prepareMetaData(
        paths,
        ids;
        constraint = is_cmip ? Constraint(constraint) : ConstraintObs(constraint),
        constraint_ts,
        level,
        filename_format,
    )
    return return_meta_data ? meta_data : _previewDataMapCore(meta_data, ids)
end


"""
    _prepareMetaData(paths_datasets, ids; kwargs...)

Return a vector of length `length(ids)` where each entry contains a Vector of MetaData.
"""
function _prepareMetaData(
    paths_datasets::Vector{Vector{String}},
    ids::Vector{String};
    constraint::AbstractConstraint,
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :cmip,
)
    if length(paths_datasets) != length(ids)
        throw(ArgumentError("'all_paths' and 'ids' must have the same length!"))
    end
    level_resolved = toLevel(level)
    fn_format = toFF(filename_format)
    all_paths = Vector{Vector{String}}(undef, length(paths_datasets))
    for (i, paths) in enumerate(paths_datasets)
        all_paths[i] = vcat(_collectPaths.(paths)...)
    end
    _getFilteredMetaData(all_paths, fn_format, constraint, constraint_ts, level_resolved)
end

"""
    _prepareMetaData(paths, ids; kwargs...)

Return a vector of length `length(ids)` where each entry contains a Vector of MetaData.
"""
function _prepareMetaData(
    paths::Vector{String},
    ids::Vector{String};
    constraint::AbstractConstraint,
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :cmip,
)
    if length(paths) != length(ids)
        throw(ArgumentError("'paths' and 'ids' must have the same length!"))
    end
    level_resolved = toLevel(level)
    fn_format = toFF(filename_format)
    all_paths = Vector{Vector{String}}(undef, length(paths))
    for (i, path) in enumerate(paths)
        all_paths[i] = _collectPaths(path)
    end
    _getFilteredMetaData(all_paths, fn_format, constraint, constraint_ts, level_resolved)
end

"""
    _prepareMetaData(paths; kwargs...)

Return a vector of length 1 whose single entry contains a Vector of MetaData.
"""
function _prepareMetaData(
    paths::Vector{String};
    constraint::AbstractConstraint,
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}} = (
        start_year = typemin(Int),
        end_year = typemax(Int),
    ),
    level::Symbol = :none,
    filename_format::Symbol = :cmip,
)
    level_resolved = toLevel(level)
    fn_format = toFF(filename_format)
    paths_to_files = vcat(_collectPaths.(paths)...)
    _getFilteredMetaData(
        [paths_to_files],
        fn_format,
        constraint,
        constraint_ts,
        level_resolved,
    )
end

"""
    _collectPaths(path::String)

Return Vector{String} with .nc files in `path` if `path` is a directory, [path] if `path`
is a .nc file, empty String[] otherwise.
"""
function _collectPaths(path::String)
    if isfile(path) && endswith(path, ".nc")
        return [path]
    elseif isdir(path)
        paths_to_files =
            filter(x -> isfile(x) && endswith(x, ".nc"), readdir(path; join = true))
        if isempty(paths_to_files)
            @warn "No .nc files found in $path "
        end
        return paths_to_files
    else
        @warn "$path is neither a directory nor a .nc file!"
        return String[]
    end
end

"""
    _getFilteredMetaData(
        paths_to_files::Vector{Vector{String}},
        fn_format::AbstractFnFormat,
        constraint::AbstractConstraint,
        constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}},
        level::AbstractLevel,
    )

# Arguments

  - `paths_to_files::Vector{Vector{String}}`: each entry refers to different dataset and
    contains paths to all files for the respective dataset
  - `fn_format::AbstractFnFormat`:
  - `constraint::AbstractConstraint`:
  - `constraint_ts::NamedTuple{(:start_year, :end_year), <:Tuple{Integer, Integer}}`:
  - `level::AbstractLevel`:
"""
function _getFilteredMetaData(
    paths_to_files::Vector{Vector{String}},
    fn_format::AbstractFnFormat,
    constraint::AbstractConstraint,
    constraint_ts::NamedTuple{(:start_year, :end_year),<:Tuple{Integer,Integer}},
    level::AbstractLevel,
)
    # TODO: add possibility to have one constraint per dataset?!
    # depending on constraint, consider ObsMeta or ModelMeta data
    T = _constrToMeta(constraint)
    # Ref makes broadcasting work (since fn_format is not a collection, Ref repeats it)
    meta_data = [_ofKind(parsePath.(paths, Ref(fn_format)), T) for paths in paths_to_files]
    _filterMeta!(meta_data, constraint, constraint_ts, fn_format, level)
    return meta_data
end

"""
    group(data::YAXArray, dim::Symbol, by::Function; new_dim::Symbol = Symbol(by))

Group `data` along dimension `dim` by the key `by(x)` of each lookup value `x`, e.g.
`group(data, Dates.month)` groups monthly data by month of the year.

Return a [`GroupedYAXArray`](@ref) that can be reduced with [`groupReduce`](@ref) as often
as needed without grouping again.

# Arguments

  - `data::YAXArray`: must have dimension `dim`.
  - `dim::Symbol`: dimension to group along.
  - `by::Function`: maps each lookup value of `dim` to its group key; keys must be sortable.

# Keywords

  - `new_dim::Symbol`: name of the dimension that replaces `dim` after reducing (default:
    name of `by`, e.g. :month for `Dates.month`; set it for anonymous functions).
"""
function group(data::YAXArray, dim::Symbol, by::Function; new_dim::Symbol = Symbol(by))
    throwErrorIfDimMissing(data, dim)
    keys_all = by.(lookup(data, dim))
    keys_uniq = sort(unique(keys_all))
    indices = [findall(==(k), keys_all) for k in keys_uniq]
    return GroupedYAXArray(data, dim, new_dim, keys_uniq, indices)
end

"""
    groupReduce(g::GroupedYAXArray, fn::Function)

Reduce every group of `g` along the grouped dimension with `fn`.

Return a YAXArray in which the grouped dimension `g.dim` is replaced, at the same position,
by `g.new_dim` with the group keys as lookup values; all other dimensions are kept.

# Arguments

  - `g::GroupedYAXArray`: as returned by [`group`](@ref).
  - `fn::Function`: maps a vector of values to a single value, e.g.
    [`meanSkipMissing`](@ref) or `maximum`.
"""
function groupReduce(g::GroupedYAXArray, fn::Function)
    arr = g.data
    idx_dim = dimnum(g.data, g.dim)
    other_sizes = Tuple(size(arr, i) for i = 1:ndims(arr) if i != idx_dim)
    out_size = ntuple(i -> i == idx_dim ? length(g.keys) : size(arr, i), ndims(arr))

    # ntuple(f, n) builds a tuple of length n by applying function f to indices 1..n
    # sample is just sample input to function fn, so that we can get the type of the return
    # value of fn next.
    sample = view(arr, ntuple(i -> i == idx_dim ? g.indices[i] : 1, ndims(arr))...)
    T = Base.promote_op(fn, typeof(sample))
    out = Array{T}(undef, out_size)

    # other_sizes does not include the dimension along which the data is reduced.
    for (i, idxs) in enumerate(g.indices)
        for I in CartesianIndices(other_sizes)
            before = Tuple(I)[1:(idx_dim-1)]
            after = Tuple(I)[idx_dim:end]
            out[before..., i, after...] = fn(view(arr, before..., idxs, after...))
        end
    end
    # replace dimension along which the data is reduced by new name
    out_dims = map(d -> DD.name(d) == g.dim ? Dim{g.new_dim}(g.keys) : d, dims(g.data))
    return YAXArray(out_dims, out, deepcopy(g.data.properties))
end

"""
    groupReduce(
        data::YAXArray, by::Function, fn::Function;
        dim::Symbol = :time, new_dim::Symbol = Symbol(by)
    )

Shortcut for `groupReduce(group(data, by; dim, new_dim), fn)`, see [`group`](@ref).
"""
function groupReduce(
    data::YAXArray,
    by::Function,
    fn::Function;
    dim::Symbol = :time,
    new_dim::Symbol = Symbol(by),
)
    return groupReduce(group(data, dim, by; new_dim), fn)
end

"""
    meanSkipMissing(x)

Mean of the non-missing values in `x`; `missing` if all values are missing.
"""
function meanSkipMissing(x)
    vals = collect(skipmissing(x))
    return isempty(vals) ? missing : stats.mean(vals)
end
