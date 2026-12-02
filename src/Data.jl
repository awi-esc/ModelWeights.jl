module Data

import CSV
import Dates
import DimensionalData as DD
import JLD2
import LinearRegression as lr
import NetCDF # needed for the .nc reader of YAXArrays
import Serialization
import StatsBase
import Statistics as stats
import YAML

using DataFrames
using Dates: DateTime
using DimensionalData: At, Where, Dim, dims, hasdim, dimnum, otherdims, lookup
using Missings: allowmissing
using YAXArrays: YAXArray, open_dataset, mapCube, concatenatecubes, InDims, OutDims

export DataMap, defineDataMap
export loadDataFromESMValTool, loadDataFromYAML
export summarizeMembers, summarizeMembers!
export GroupedYAXArray, group, groupReduce, meanSkipMissing
export subsetModelData, subsetModelData!, sharedModels
export MODEL_MEMBER_DELIM

const MODEL_MEMBER_DELIM = "#"
# maps from file name as retrieved from metadata to name in the filename itself
const MODEL_NAME_FIXES =
    Dict("FGOALS_g2" => "FGOALS-g2", "ACCESS1.3" => "ACCESS1-3", "FIO-ESM" => "fio-esm")

# These are taken from https://github.com/WCRP-CMIP/CMIP6_CVs/blob/main/CMIP6_grid_label.json
const CMIP6_GRID_LABELS = Set([
    "gm",
    "gn",
    "gna",
    "gng",
    "gnz",
    "gr",
    "gr1",
    "gr1a",
    "gr1g",
    "gr1z",
    "gr2",
    "gr2a",
    "gr2g",
    "gr2z",
    "gr3",
    "gr3a",
    "gr3g",
    "gr3z",
    "gr4",
    "gr4a",
    "gr4g",
    "gr4z",
    "gr5",
    "gr5a",
    "gr5g",
    "gr5z",
    "gr6",
    "gr6a",
    "gr6g",
    "gr6z",
    "gr7",
    "gr7a",
    "gr7g",
    "gr7z",
    "gr8",
    "gr8a",
    "gr8g",
    "gr8z",
    "gr9",
    "gr9a",
    "gr9g",
    "gr9z",
    "gra",
    "grg",
    "grz",
])

## -------------------------------- Levels for filtering -------------------------------- #
abstract type AbstractLevel end
struct LevMember <: AbstractLevel end
struct LevModel <: AbstractLevel end
struct LevNone <: AbstractLevel end

# Internal conversion from Symbol to level type
const LEVELS = Dict{Symbol,AbstractLevel}(
    :member => LevMember(),
    :model => LevModel(),
    :none => LevNone(),
)
toLevel(l::Symbol) = get(LEVELS, l) do
    throw(ArgumentError("invalid level :$l, expected one of: $(collect(keys(LEVELS)))"))
end
toLevel(l::AbstractLevel) = l


## -------------------------------------- Meta Data -------------------------------------- #
mutable struct MetaData
    variable::String
    experiment::String
    alias::String
    timerange::String
    subdir::String
    id::String
    variable_long::Union{String,Nothing}
    statistic::Union{String,Nothing}
    esmvaltoolPreproc::Union{String,Nothing}

    function MetaData(
        variable::String,
        experiment::String,
        alias::String,
        timerange::String,
        subdir::String,
        id::String,
        variable_long::Union{String,Nothing},
        statistic::Union{String,Nothing},
        esmvaltoolPreproc::Union{String,Nothing},
    )
        if any(map(isempty, [variable, experiment, alias]))
            throw(
                ArgumentError(
                    "alias (name of diagnostic in ESMValTool), variable and experiment must be provided!Found: variable: $variable, experiment: $experiment, alias: $alias",
                ),
            )
        end
        if absent(subdir)
            subdir =
                !absent(statistic) ? join([variable, statistic], "_") :
                throw(ArgumentError("Either subdir or statistic must be provided!"))
        end
        id_built = join([subdir, alias], "_")
        if !isempty(id)
            # if id and statistics are given, it must hold: id = variable_statistic
            if id_built != id
                throw(
                    ArgumentError(
                        "ID must be identical to SUBDIR_ALIAS, if SUBDIR isn't provide it is assumed to equal VARIABLE_STATISTIC",
                    ),
                )
            end
        end
        return new(
            variable,
            experiment,
            alias,
            timerange,
            subdir,
            id_built,
            variable_long,
            statistic,
            esmvaltoolPreproc,
        )
    end
end

function MetaData(
    variable::String,
    experiment::String,
    alias::String;
    timerange::String = "",
    subdir::String = "",
    id::String = "",
    variable_long::Union{String,Nothing} = nothing,
    statistic::Union{String,Nothing} = nothing,
    esmvaltoolPreproc::Union{String,Nothing} = nothing,
)
    return MetaData(
        variable,
        experiment,
        alias,
        timerange,
        subdir,
        id,
        variable_long,
        statistic,
        esmvaltoolPreproc,
    )
end

const DataMap = Dict{String,YAXArray}

function defineDataMap(data::Vector{<:YAXArray}, ids::Vector{String})
    if length(data) != length(ids)
        throw(ArgumentError("data and ids must have same size to build up DataMap"))
    end
    dm = DataMap()
    for (d, id) in zip(data, ids)
        if haskey(dm, id) # merge on model dimension
            model_dim = modelDim(d)
            if modelDim(dm[id]) != model_dim
                throw(
                    ArgumentError(
                        "Cant join two identical ids, with :member and :model dimension.",
                    ),
                )
            end
            dm[id] = mergeYAX(dm[id], d, model_dim)
        else
            dm[id] = d
        end
    end
    return dm
end

## ----------------------------------- Filename formats ---------------------------------- #
abstract type AbstractFnFormat end
struct ESMVTFormat <: AbstractFnFormat end
struct CMIPFormat <: AbstractFnFormat end

# Internal conversions
const FILE_FORMATS = Dict(:cmip => CMIPFormat(), :esmvaltool => ESMVTFormat())

toFF(f::Symbol) = get(FILE_FORMATS, f) do
    throw(
        ArgumentError(
            "invalid filename format :$f, expected one of: $(collect(keys(FILE_FORMATS)))",
        ),
    )
end

function _parseFormat(format_string::String)
    parts = split(format_string, "_")
    return Dict(Symbol(lowercase(p)) => i for (i, p) in enumerate(parts))
end

# precomputed at definition time
const CMIP5_ESMVT_FIELD_INDICES =
    _parseFormat("MIP_MODEL_TABLEID_EXPERIMENT_VARIANT_VARIABLE")
const CMIP5_ESMVT_FIELD_INDICES_TR =
    _parseFormat("MIP_MODEL_TABLEID_EXPERIMENT_VARIANT_VARIABLE_TIMERANGE")
const CMIP6_ESMVT_FIELD_INDICES =
    _parseFormat("MIP_MODEL_TABLEID_EXPERIMENT_VARIANT_VARIABLE_GRID")
const CMIP6_ESMVT_FIELD_INDICES_TR =
    _parseFormat("MIP_MODEL_TABLEID_EXPERIMENT_VARIANT_VARIABLE_GRID_TIMERANGE")

const CMIP5_FIELD_INDICES = _parseFormat("VARIABLE_TABLEID_MODEL_EXPERIMENT_VARIANT")
const CMIP5_FIELD_INDICES_TR =
    _parseFormat("VARIABLE_TABLEID_MODEL_EXPERIMENT_VARIANT_TIMERANGE")
const CMIP6_FIELD_INDICES = _parseFormat("VARIABLE_TABLEID_MODEL_EXPERIMENT_VARIANT_GRID")
const CMIP6_FIELD_INDICES_TR =
    _parseFormat("VARIABLE_TABLEID_MODEL_EXPERIMENT_VARIANT_GRID_TIMERANGE")

const OBS_FIELD_INDICES = _parseFormat("PROJECT_MODEL_TYPE_VERSION_TABLEID_VARIABLE")
const OBS_FIELD_INDICES_TR =
    _parseFormat("PROJECT_MODEL_TYPE_VERSION_TABLEID_VARIABLE_TIMERANGE")

## ------------------------------- Model and Obs Meta Data ------------------------------- #
abstract type AbstractMeta end
struct ModelMeta <: AbstractMeta
    fn::String
    path::String
    variable::SubString{String}
    tableid::SubString{String} # e.g., Amon, Omon, etc.
    model::SubString{String}
    experiment::SubString{String}
    variant::SubString{String}
    grid::Union{Nothing,SubString{String}} # only given for CMIP6 data, not for CMIP5
    mip::Union{Nothing,SubString{String}} # which model intercomparison project, e.g. CMIP6
    timerange::Union{Nothing,SubString{String}}
    member_id::String

    function ModelMeta(
        fn::String,
        path::String,
        variable::SubString{String},
        tableid::SubString{String},
        model::SubString{String},
        experiment::SubString{String},
        variant::SubString{String},
        grid::Union{Nothing,SubString{String}},
        mip::Union{Nothing,SubString{String}},
        timerange::Union{Nothing,SubString{String}},
    )
        member_id = string(model, MODEL_MEMBER_DELIM, variant)
        if !isnothing(grid)
            member_id = string(member_id, "_", grid)
        end
        if !isnothing(mip) && lowercase(mip) == "cmip6"
            isnothing(grid) && throw(ArgumentError("CMIP6 models must define a grid!"))
        end
        new(
            fn,
            path,
            variable,
            tableid,
            model,
            experiment,
            variant,
            grid,
            mip,
            timerange,
            member_id,
        )
    end
end

function ModelMeta(;
    fn::String,
    path::String,
    variable::SubString{String},
    tableid::SubString{String},
    model::SubString{String},
    experiment::SubString{String},
    variant::SubString{String},
    grid::Union{Nothing,SubString{String}},
    mip::Union{Nothing,SubString{String}},
    timerange::Union{Nothing,SubString{String}},
)
    # if !isnothing(timerange)
    #     # verify format for monthly data: yyyymm-yyyymm #TODO
    # end
    ModelMeta(fn, path, variable, tableid, model, experiment, variant, grid, mip, timerange)
end

struct ObsMeta <: AbstractMeta
    fn::String
    path::String
    variable::SubString{String}
    tableid::SubString{String}
    model::SubString{String}
    project::SubString{String}
    type::SubString{String}
    version::SubString{String}
    timerange::Union{Nothing,SubString{String}}
end

function ObsMeta(;
    fn::String,
    path::String,
    variable::SubString{String},
    tableid::SubString{String},
    model::SubString{String},
    project::SubString{String},
    type::SubString{String},
    version::SubString{String},
    timerange::Union{Nothing,SubString{String}},
)
    ObsMeta(fn, path, variable, tableid, model, project, type, version, timerange)
end

const PreviewMap = Dict{String,Vector{AbstractMeta}}

## ------------------------------------- Constraints ------------------------------------- #
abstract type AbstractConstraint end
@kwdef struct ConstraintObs <: AbstractConstraint
    filenames::Vector{String} = String[]
    variables::Vector{String} = String[]
    tableids::Vector{String} = String[]
    models::Vector{String} = String[]
    projects::Vector{String} = String[]
    types::Vector{String} = String[]
    versions::Vector{String} = String[]
end

@kwdef struct Constraint <: AbstractConstraint
    filenames::Vector{String} = String[]
    variables::Vector{String} = String[]
    tableids::Vector{String} = String[]
    models::Vector{String} = String[]
    experiments::Vector{String} = String[]
    variants::Vector{String} = String[]
    grids::Vector{String} = String[] # in CMIP standard only given for CMIP6, not CMIP5
    mips::Vector{String} = String[] # in CMIP standard only given for CMIP5, not CMIP6
    members::Vector{String} = String[] # only applicable to model data, not observations
end

const RECIPE_CONSTRAINT_KEYS = (:aliases, :timeranges, :base_subdirs, :level_shared)

function _fromDict(
    constraint::Dict,
    ::Type{T};
    warn::Bool = true,
) where {T<:AbstractConstraint}
    fields = Dict{Symbol,Vector{String}}()
    valid_keys = fieldnames(T)
    irrelevant_keys = Symbol[]
    for (k, v) in constraint
        key = Symbol(k)
        if key in valid_keys
            fields[key] = String.(v)
        elseif warn && !(key in RECIPE_CONSTRAINT_KEYS)
            push!(irrelevant_keys, key)
        end
    end
    if warn && !isempty(irrelevant_keys)
        @warn "The following entries in constraints are invalid and not taken into account: $(irrelevant_keys).
        Valid keys are: $(valid_keys)
        additionally for esmvaltool recipes: $(RECIPE_CONSTRAINT_KEYS)."
    end
    T(; fields...)
end

Constraint(constr::Dict; warn::Bool = true) = _fromDict(constr, Constraint; warn)
ConstraintObs(constr::Dict; warn::Bool = true) = _fromDict(constr, ConstraintObs; warn)

_constrToMeta(::Constraint) = ModelMeta
_constrToMeta(::ConstraintObs) = ObsMeta

const CONSTRAINTS_TO_META = Dict(
    :filenames => :fn,
    :variables => :variable,
    :tableids => :tableid,
    :models => :model,
    :experiments => :experiment,
    :variants => :variant,
    :grids => :grid,
    :mips => :mip,
    :projects => :project,
    :types => :type,
    :versions => :version,
    :members => :member_id,
)

## ---------------------- Convenience structs -------------------------------------------- #
"""
    GroupedYAXArray

Result of [`group`](@ref): the data together with the indices along the grouped dimension
`dim` for every group key. Reduce it with [`groupReduce`](@ref); `g[i]` returns the data of
the i-th group.

# Fields

  - `data::YAXArray`: the grouped data.
  - `dim::Symbol`: dimension along which the data is grouped, e.g. :time.
  - `new_dim::Symbol`: name of the dimension that replaces `dim` after reducing, e.g. :month.
  - `keys::Vector`: sorted unique group keys, e.g. 1:12 for months.
  - `indices::Vector{Vector{Int}}`: indices in `dim` for every group in `keys`.
"""
struct GroupedYAXArray
    data::YAXArray
    dim::Symbol
    new_dim::Symbol
    keys::Vector # TODO: rename to grp_names
    indices::Vector{Vector{Int}}
end




## ---------------------------- Extensions for Base functions ---------------------------- #
Base.length(g::GroupedYAXArray) = length(g.keys)
Base.getindex(g::GroupedYAXArray, i::Integer) =
    selectdim(g.data, dimnum(g.data, g.dim), g.indices[i])

function Base.show(io::IO, ::MIME"text/plain", g::GroupedYAXArray)
    n = length(g.keys)
    sizes = length.(g.indices)
    shown_keys =
        n <= 6 ? join(g.keys, ", ") : "$(join(g.keys[1:3], ", ")), …, $(g.keys[end])"
    shown_sizes = allequal(sizes) ? "$(first(sizes)) each" : join(sizes, ", ")
    others = otherdims(g.data, g.dim)
    shown_others =
        isempty(others) ? "none" :
        join(["$(DD.name(d)) ($(length(d)))" for d in others], ", ")
    println(io, "GroupedYAXArray: :$(g.dim) → :$(g.new_dim), $n groups")
    println(io, "  keys:       ", shown_keys)
    println(io, "  sizes:      ", shown_sizes)
    print(io, "  other dims: ", shown_others)
end

function Base.isempty(constr::AbstractConstraint)
    all(f -> isempty(getfield(constr, f)), fieldnames(typeof(constr)))
end

# ::MIME"text/plain" : for REPL output
function Base.show(io::IO, ::MIME"text/plain", x::DataMap)
    println(io, "::DataMap")
    names = sort(collect(keys(x)))
    for k in names
        v = x[k]
        println(io, "$k: $(size(v))")
    end
end

function Base.show(io::IO, ::MIME"text/plain", x::PreviewMap)
    println(io, "::PreviewMap")
    for (k, v) in x
        println(io, "$k: $(size(v))")
    end
end

function Base.show(
    io::IO,
    ::MIME"text/plain",
    x::Union{MetaData,AbstractMeta,AbstractConstraint},
)
    fields = map(f -> (f, getfield(x, f)), fieldnames(typeof(x)))
    fields = filter(field -> !isnothing(field[2]), fields)
    map(f -> println(io, f), fields)
end

"""
# Usage

m2 = copy(m; variable = SubString("siconc")) # this will use all fields of m except for
:variable which is set to "siconc", it maps to a SubString, since that's the type that is
expected in struct MetaData.
"""
function Base.copy(m::ModelMeta; kwargs...)
    grid = isnothing(m.grid) ? nothing : get(kwargs, :grid, m.grid)
    mip = isnothing(m.mip) ? nothing : get(kwargs, :mip, m.mip)
    ModelMeta(;
        fn = get(kwargs, :fn, m.fn),
        path = get(kwargs, :path, m.path),
        variable = get(kwargs, :variable, m.variable),
        tableid = get(kwargs, :tableid, m.tableid),
        model = get(kwargs, :model, m.model),
        experiment = get(kwargs, :experiment, m.experiment),
        variant = get(kwargs, :variant, m.variant),
        grid = grid,
        mip = mip,
        timerange = get(kwargs, :timerange, m.timerange),
    )
end
## ---------------------------------- Other source code ---------------------------------- #
include("data-utils.jl")
include("data-functions.jl")
include("helper-functions.jl")
include("diagnostics.jl")

end
