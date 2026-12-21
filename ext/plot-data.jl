"""
    function plotValsOnMap!(
        gp::GridPosition, means::YAXArray, title::String;
        color_interval = :RdBu,
        color_neg = :Blues,
        color_pos = :Reds,
        color_range::Union{Nothing, Tuple} = nothing,
        color_map = nothing,
        legend_label::String = "",
        xlabel::String = "Longitude",
        ylabel::String = "Latitude",
        xlabel_rotate::Number = 0,
        xticks::Union{AbstractArray, Nothing} = nothing,
        yticks::Union{AbstractArray, Nothing} = nothing,
        east_west_labels::Bool = false,
        alpha::Number = 0.8,
        fontsize::Number = 20,
        hidedecorations::Bool = false,
        add_colorbar::Bool = true,
        colorbar_pos::Symbol = :r,
        rounded_proj::Bool = false,
        colorbar_size::Int = 15
    )

Plot contours of world with an overlayed heatmap of the input data.

# Arguments

  - means::YAXArray, must have dimensions :lon, :lat

# Keywords

  - `color_range::Union{Nothing, Tuple}`: Real values, outside this range, a single color is used.
    If not given, `color_range` is set to the minimum/maximum values of the data.
  - `color_map`: e.g., `cgrad(:Blues, rev=true)`
"""
function plotValsOnMap!(
    gp::GridPosition,
    means::YAXArray,
    title::String;
    color_range::Union{Nothing,Tuple} = nothing,
    color_map = nothing,
    legend_label::String = "",
    xlabel::String = "Longitude",
    ylabel::String = "Latitude",
    xlabel_rotate::Number = 0,
    xticks::Union{AbstractArray,Nothing} = nothing,
    yticks::Union{AbstractArray,Nothing} = nothing,
    east_west_labels::Bool = false,
    alpha::Number = 0.8,
    fontsize::Number = 20,
    hidedecorations::Bool = false,
    add_colorbar::Bool = true,
    colorbar_pos::Symbol = :r,
    rounded_proj::Bool = false,
    colorbar_size::Int = 15,
    lowclip = nothing,
    highclip = nothing,
)
    means = Data.sortLongitudesWest2East(means)
    means = Data.lon360to180(means)
    dims_lat = Array(dims(means, :lat))
    dims_lon = Array(dims(means, :lon))
    # scaling plot
    lon_min, lon_max = minimum(dims_lon) - 1, maximum(dims_lon) + 1
    lat_min, lat_max = minimum(dims_lat) - 1, maximum(dims_lat) + 1
    lon = range(lon_min, stop = lon_max, length = length(dims_lon))
    lat = range(lat_min, stop = lat_max, length = length(dims_lat))
    # axis ticks and labels
    xticks = isnothing(xticks) ? Int.(ceil.([dims_lon[1], dims_lon[end]])) : xticks
    yticks = isnothing(yticks) ? Int.(ceil.([dims_lat[1], dims_lat[end]])) : yticks
    lon_labels =
        east_west_labels ? longitude2EastWest.(xticks) : map(x -> x * "°", string.(xticks))
    lat_labels =
        east_west_labels ? latitude2NorthSouth.(yticks) : map(x -> x * "°", string.(yticks))
    x_ticks_labels = (xticks, lon_labels)
    y_ticks_labels = (yticks, lat_labels)

    vals = coalesce.(Array(means), NaN)
    vals = filter(x -> !isnan(x), vals)
    if isnothing(color_range)
        color_range = extrema(vals)
    else
        vals = filter(x -> x >= color_range[1] && x <= color_range[2], vals)
    end
    if isnothing(color_map)
        color_map = mapValsToColorScheme(vals)
    end

    color_low = isnothing(lowclip) ? color_map[1] : lowclip
    color_high = isnothing(highclip) ? color_map[end] : highclip

    if rounded_proj
        ax = GeoMakie.GeoAxis(
            gp;
            title = title,
            titlesize = fontsize,
            titlefont = :regular,
            dest = "+proj=robin",
        )
        hm = contourf!(
            ax,
            dims_lon,
            dims_lat,
            coalesce.(Array(means), NaN);
            colormap = color_map,
            levels = range(color_range[1], color_range[2], length = length(color_map)),
            extendlow = color_low,
            extendhigh = color_high,
        )
    else
        ax = Axis(
            gp,
            title = title,
            xlabel = xlabel,
            ylabel = ylabel,
            xticklabelrotation = xlabel_rotate,
            xticks = x_ticks_labels,
            yticks = y_ticks_labels,
            limits = ((xticks[1], xticks[end]), (yticks[1], yticks[end])),
            xticksize = 0,
            yticksize = 0,
            xticklabelsize = fontsize,
            yticklabelsize = fontsize,
            titlesize = fontsize,
            titlefont = :bold,
        )
        # heatmap with colorrange maps
        hm = heatmap!(
            ax,
            lon,
            lat,
            coalesce.(Array(means), NaN);
            colormap = color_map,
            colorrange = color_range,
            alpha = alpha,
            lowclip = color_low,
            highclip = color_high,
        )
    end
    lines!(GeoMakie.coastlines(); color = :black, linewidth = 0.8)
    if add_colorbar
        addColorBar(
            _colorbarPosition(gp, colorbar_pos),
            color_map,
            color_range,
            colorbar_pos;
            legend_label,
            fontsize,
            colorbar_size,
            lowclip,
            highclip,
        )
    end
    if hidedecorations
        hidedecorations!(ax)
    end
    return ax, hm
end

function plotValsOnMap(
    means::AbstractArray,
    title::String;
    color_range::Union{Nothing,Tuple} = nothing,
    color_map = nothing,
    legend_label::String = "",
    xlabel::String = "Longitude",
    ylabel::String = "Latitude",
    xlabel_rotate::Number = 0,
    xticks::Union{AbstractArray,Nothing} = nothing,
    yticks::Union{AbstractArray,Nothing} = nothing,
    east_west_labels::Bool = false,
    alpha::Number = 0.8,
    fontsize::Number = 20,
    hidedecorations::Bool = false,
    add_colorbar::Bool = true,
    colorbar_pos::Symbol = :r,
    colorbar_size::Int = 15,
    rounded_proj::Bool = false,
)
    f = Figure()
    plotValsOnMap!(
        f[1, 1],
        means,
        title;
        color_range,
        color_map,
        legend_label,
        xlabel,
        ylabel,
        xlabel_rotate,
        xticks,
        yticks,
        east_west_labels,
        alpha,
        fontsize,
        hidedecorations,
        add_colorbar,
        colorbar_pos,
        colorbar_size,
        rounded_proj,
    )
    return f
end


"""
plotAMOC!(gp::GridPosition, data::DimArray)

    Plot AMOC strength for variable "amoc".
"""
function plotAMOC!(gp::GridPosition, data::YAXArray)
    t = "variable: amoc, experiment: " * data.properties["experiment_id"]

    unit = get(data.properties, "units", "")
    xlab = isempty(unit) ? "" : "Transport in " * unit
    ax = Axis(gp, title = join(["AMOC strength (at 26.5°N)", t], "\n"), xlabel = xlab)
    if length(dims(data)) == 1
        # data for full period
        hist!(ax, Array(data))
    else
        # seasonal data
        for i = 1:4
            hist!(ax, Array(data[i, :]), scale_to = -0.6, offset = i, direction = :x)
        end
        ax.xlabel = "season"
    end
    return fig
end


"""
    plotEnsembleSpread(
        data::YAXArray; fn::Function=stats.median, title::String="", ylabel::String=""
    )

Plot models against values of all model members. Add summary statistics (default: median)
when computed across all model members and when average values across members of each model
are computed first.

# Arguments:

  - `data::YAXArray`: must have single dimension :member.
  - `fn::Function=stats.median`: function to summarize data.
  - `title::String`: (optional) plot title.
  - `ylabel::String`: (optional) label for y-axis.
"""
function plotEnsembleSpread(
    data::YAXArray;
    fn::Function = stats.median,
    title::String = "",
    ylabel::String = "",
)
    if !hasdim(data, :member) || length(otherdims(data, :member)) >= 1
        msg = "To plot ensemble spread input data must have a single dimension :member"
        throw(ArgumentError(msg))
    end
    members = collect(lookup(data, :member))
    df = Data.setLookupsFromMemberToModel(data, [:member])
    models = collect(lookup(df, :model))
    model_labels = unique(models)
    model_ints = collect(1:length(members))
    for (i, m) in enumerate(model_labels)
        indices = findall(models .== m)
        model_ints[indices] .= i
    end

    counts = Data.countMap(model_ints)
    model_labels = map(((i, x),) -> x * " ($(string(counts[i])))", enumerate(model_labels))

    units = get(df.properties, "units", nothing)
    if !isnothing(units)
        if length(unique(units)) != 1
            @warn "Not all data is defined in the same units! Found: $(units)!"
        end
    end

    fig = Figure()
    ax = Axis(
        fig[1, 1],
        xlabel = "Models",
        ylabel = ylabel,
        title = title,
        xticks = (1:length(model_labels), model_labels),
        xticklabelrotation = pi / 2,
    )
    scatter!(ax, model_ints, collect(df.data))

    summarized_members = fn(df)
    summarized_avg_models = fn(Data.summarizeMembers(data))
    fn_name = string(nameof(fn))
    l1, l2 =
        fn_name * " across all members", fn_name * " members first summarized within model"
    hlines!(ax, summarized_members; linestyle = :dash, color = :magenta, label = l1)
    hlines!(ax, summarized_avg_models; linestyle = :dash, color = :green, label = l2)
    axislegend(fontsize = 10)
    return fig
end

"""
    plotTimeseries!(ax::Axis, data::AbstractArray;)

Add timeseries of `data` to `ax`; one line for every entry of the dimension other than
`dim_name`. Return vector of the line plots (followed by the band plot if `uncertainties`
are given).

# Arguments:

  - `data::AbstractArray`: must have dimension `dim_name` (default: :time) and possibly one
    other dimension.
  - `uncertainties`: only for data with a single dimension; must have dimension :confidence
    with lookup values "lower" and "upper".
  - `dim_name::Symbol`: name of the dimension along which the timeseries are plotted.
  - `use_index::Bool`: if true, data is plotted against 1:n instead of against the values of
    dimension `dim_name`.
  - `colors`: single color used for all lines or vector with one color for every line; if
    nothing, default Makie colors are used.
  - `color_unc`: color of uncertainty band; if nothing, color of the line is used if it was
    given, otherwise :darkgrey.
  - `labels`: single label or vector with one label for every line; if nothing, lines of data
    with two dimensions are labeled with the values of the dimension other than `dim_name`.
  - `label_unc::String`: label of the uncertainty band.
  - `linestyle::Symbol`: linestyle used for all lines.
  - `linewidth`: linewidth used for all lines.
  - `alpha`: transparency of the uncertainty band.
"""
function plotTimeseries!(
    ax::Axis,
    data::AbstractArray;
    uncertainties::Union{AbstractArray,Nothing} = nothing,
    dim_name::Symbol = :time,
    use_index::Bool = false,
    colors::Union{Symbol,AbstractVector,Nothing} = nothing,
    color_unc = nothing,
    labels::Union{AbstractString,AbstractVector,Nothing} = nothing,
    label_unc::String = "",
    linestyle::Union{Symbol,AbstractVector{Symbol}} = :solid,
    linewidth::Union{Int,AbstractVector{Int}} = 3,
    alpha = 0.5, # just for the uncertainy band
)
    nb_dims = ndims(data)
    if nb_dims > 2
        throw(
            ArgumentError(
                "Timeseries can only be plotted for data with dimension $(dim_name) and just one other dimension.",
            ),
        )
    end
    if nb_dims == 2 && !isnothing(uncertainties)
        throw(
            ArgumentError(
                "Uncertainties can only be plotted for data with a single dimension.",
            ),
        )
    end
    # doesnt really makes sense to just assume years
    # timesteps = Array(dims(data, dim_name))
    # if use_index
    #     timesteps = 1:length(timesteps)
    # elseif typeof(timesteps[1]) == DateTime
    #     timesteps = map(x -> Dates.year(x), timesteps)
    # end
    timesteps = use_index ? Array(range(1, length(timesteps))) : Array(dims(data, dim_name))

    idx_time_dim = dimnum(data, dim_name)
    idx_other_dim = idx_time_dim == 1 ? 2 : 1
    n = nb_dims == 1 ? 1 : size(data, idx_other_dim)
    if isnothing(labels) && nb_dims == 2
        labels = string.(Array(dims(data)[idx_other_dim]))
    end
    lws = isa(linewidth, Int) ? fill(linewidth, n) : linewidth
    lsts = isa(linestyle, Symbol) ? fill(linestyle, n) : linestyle
    clrs = isa(colors, Symbol) ? fill(colors, n) : colors
    lbls = isa(labels, AbstractString) ? fill(labels, n) : labels

    checkSize(vec, n) = isnothing(vec) || length(vec) == n
    checkSize(lws, n) ||
        throw(ArgumentError("Got $(length(lws)) linewidths for $n timeseries."))
    checkSize(lsts, n) ||
        throw(ArgumentError("Got $(length(lsts)) linestyles for $n timeseries."))
    isnothing(colors) ||
        checkSize(clrs, n) ||
        throw(ArgumentError("Got $(length(clrs)) colors for $n timeseries."))
    isnothing(labels) ||
        checkSize(lbls, n) ||
        throw(ArgumentError("Got $(length(lbls)) labels for $n timeseries."))

    plots = []
    for idx = 1:n
        vals = nb_dims == 1 ? data : selectdim(data, idx_other_dim, idx)
        kwargs = Dict{Symbol,Any}(:linestyle => lsts[idx], :linewidth => lws[idx])
        if !isnothing(colors)
            kwargs[:color] = clrs[idx]
        end
        if !isnothing(labels)
            kwargs[:label] = lbls[idx]
        end
        push!(plots, lines!(ax, timesteps, vec(coalesce.(vals, NaN)); kwargs...))
    end
    if !isnothing(uncertainties)
        if isnothing(color_unc)
            color_unc = isnothing(colors) ? :darkgrey : clrs[1]
        end
        bandplot = band!(
            ax,
            timesteps,
            Array(vec(coalesce.(uncertainties[confidence=At("lower")], NaN))),
            Array(vec(coalesce.(uncertainties[confidence=At("upper")], NaN))),
            color = (color_unc, alpha),
            label = label_unc,
        )
        push!(plots, bandplot)
    end
    return plots
end


"""
    plotTimeseries(
        data::YAXArray;
        dim_name::Symbol = :time,
        n_step::Int = 10,
        xlabel = "time",
        ylabel = "",
        title = "",
        legend_title = "",
        add_legend = true,
        legend_nb_rows::Union{Int,Nothing} = nothing,
        fig_size::Union{Tuple,Nothing} = nothing,
        kwargs...
    )

Plot timeseries of `data` against the indices of dimension `dim_name` (default :time) in a new figure.

For data with two dimensions, a legend with one entry for every line is added below the plot.

# Arguments:

  - `data::YAXArray`: must have dimension `dim_name` (default: :time) and possibly one other dimension
  - `dim_name::Symbol`: name of the dimension along which the timeseries are plotted.
  - `n_step::Int`: distance between xticks.
  - `xlabel`: label of the x-axis.
  - `ylabel`: label of the y-axis.
  - `title`: title of the axis.
  - `legend_title`: title of the legend (only for data with two dimensions).
  - `add_legend`: whether to add a legend.
  - `legend_nb_rows::Union{Int,Nothing}`: number of rows of the legend; if nothing, one row
    is used for every 4 lines.
  - `fig_size::Union{Tuple,Nothing}`: size of the figure; if nothing, Makie's default size
    is used.
  - `kwargs...`: passed on to `plotTimeseries!`.
"""
function plotTimeseries(
    data::YAXArray;
    dim_name::Symbol = :time,
    n_step::Int = 10,
    xticks = nothing,
    xticklabelrotation = 0,
    xlabel = "time",
    ylabel = "",
    title = "",
    legend_title = "",
    add_legend = true,
    legend_nb_rows::Union{Int,Nothing} = nothing,
    fig_size::Union{Tuple,Nothing} = nothing,
    kwargs...,
)
    nt = length(dims(data, dim_name))
    if isnothing(xticks)
        ticks = nt < n_step ? (1:nt) : [1, (n_step:n_step:nt)...]
        xticks = (ticks, string.(ticks))
    end
    f = isnothing(fig_size) ? Figure() : Figure(size = fig_size)
    ax = Axis(
        f[1, 1],
        xlabel = xlabel,
        ylabel = ylabel,
        title = title,
        xticks = xticks,
        xticklabelrotation = xticklabelrotation,
    )
    plots = plotTimeseries!(ax, data; dim_name, use_index = true, kwargs...)

    if ndims(data) == 2 && add_legend
        addLegend!(
            f[2, 1],
            plots;
            nbanks = isnothing(legend_nb_rows) ? 1 : legend_nb_rows,
            title = legend_title,
        )
    end
    return f
end


"""
    plotTempGraph

    # TODO: change quantileLabels and uncertainty_ranges, the latter should contain
    # the quantile labels
"""
function plotTempGraph(
    data::YAXArray,
    averages::NamedTuple,
    uncertainty_ranges::NamedTuple,
    title::String;
    ylabel::String = "",
)
    f = Figure()
    years = Dates.year.(Array(dims(data, :time)))
    xticks = years[1]:20:years[end]
    units = unique(get(data.properties, "units", []))
    if length(units) > 1
        throw(ArgumentError("multiple units in data!"))
    elseif isempty(units)
        @warn "plotTempGraph: no units given in metadata!"
    end
    unit = !isempty(units) ? units[1] : ""
    ylab =
        isempty(ylabel) ? (isempty(unit) ? "Temperature" : "Temperature in $unit") : ylabel
    ax = Axis(
        f[1, 1],
        xticks = (xticks, string.(xticks)),
        limits = ((years[1] - 10, years[end] + 10), (-1, 5)),
        title = title,
        xlabel = "Year",
        ylabel = ylab,
    )
    # add ranges TODO: make label with fn argument
    lower_unw = collect(uncertainty_ranges.unweighted[confidence=At("lower")])
    upper_unw = collect(uncertainty_ranges.unweighted[confidence=At("upper")])
    band!(
        ax,
        years,
        coalesce.(lower_unw, NaN),
        coalesce.(upper_unw, NaN),
        color = (:red, 0.2),
        label = "Non-weighted 16.7-83.3 perc range",
    )
    lower_weighted = collect(uncertainty_ranges.weighted[confidence=At("lower")])
    upper_weighted = collect(uncertainty_ranges.weighted[confidence=At("upper")])
    band!(
        ax,
        years,
        coalesce.(lower_weighted, NaN),
        coalesce.(upper_weighted, NaN),
        color = (:green, 0.2),
        label = "Weighted 16.7-83.3perc range",
    )
    # add results for each model model seperately
    for m in dims(data, :member)
        y = data[member=At(m)]
        lines!(
            ax,
            years,
            Array(y),
            color = :gray80,
            linewidth = 1,
            label = "Ensemble members",
        )
    end
    lines!(ax, years, vec(averages.unweighted), color = :red, label = "Non-weighted mean")
    lines!(ax, years, vec(averages.weighted), color = :green, label = "Weighted mean")
    axislegend(ax, merge = true, position = :lt)
    return f
end


function makeScatterPlot(
    xs::AbstractArray{<:Union{Missing,Number}},
    ys::AbstractArray{<:Union{Missing,Number}};
    captions::NamedTuple = (x = "", y = "", title = ""),
    xtick_labels::Union{Vector{String},Nothing} = nothing,
    xticklabelrotation::Number = pi / 2,
    legend::NamedTuple = (label = "", position = :rc, color = :red),
    greyed_area::NamedTuple = (
        y1 = Inf,
        y2 = Inf,
        label = "",
        summary_val = Inf,
        summary_stat = "",
    ),
    add_lines::Bool = true,
)
    f = Figure()
    ax =
        isnothing(xtick_labels) ?
        Axis(f[1, 1], title = captions.title, xlabel = captions.x, ylabel = captions.y) :
        Axis(
            f[1, 1],
            xticks = (xs, xtick_labels),
            title = captions.title,
            xlabel = captions.x,
            ylabel = captions.y,
            xticklabelrotation = xticklabelrotation,
        )
    if add_lines
        lines!(ax, Array(xs), Array(ys), color = legend.color, label = legend.label)
    end
    scatter!(ax, Array(xs), Array(ys), color = legend.color, label = legend.label)

    if !isinf(greyed_area.y1) && !isinf(greyed_area.y2)
        band!(
            xs,
            greyed_area.y1,
            greyed_area.y2,
            color = (:gray, 0.5),
            label = greyed_area.label,
        )
        lines!(
            ax,
            xs,
            repeat([greyed_area.summary_val], length(xs)),
            color = (:gray, 0.5),
            label = greyed_area.summary_stat,
        )
    end
    if !isempty(legend.label)
        axislegend(ax, merge = true, position = legend.position)
    end
    return (f, ax)
end


function plotECDF(
    vals::Vector{<:Number};
    variable::String = "",
    title::String = "Empirical CDF",
)
    fn = ecdf(vals)
    indices = sortperm(vals)
    sorted = unique(vals[indices])
    f = Figure()
    ax = Axis(
        f[1, 1],
        xticks = vals,
        title = title,
        ylabel = "Cumulative Probability",
        xlabel = variable,
    )
    ylims!(0, 1)
    for (i, v) in enumerate(sorted[1:(end-1)])
        p = fn(v)
        next_v = sorted[i+1]
        scatter!(v, p, color = :grey)
        lines!([v, sorted[i+1]], [p, p], color = :grey)
        lines!([next_v, next_v], [p, fn(next_v)], color = :grey)
    end
    return f
end


function plotPDF(
    xs,
    ys,
    xlabel::String;
    samples::Vector{<:Number},
    selected_samples::Vector{<:Number},
    selected_names::Vector{String},
    label::String = "",
    label_samples::String = "",
    markersize::Number = 20,
    ncols_leg::Number = 2,
    label_size::Number = 12,
    colors,
)
    f_pdf = Figure()
    ax = Axis(f_pdf[1, 1], xlabel = xlabel, ylabel = "Density")
    if isempty(label)
        scatter!(ax, xs, ys)
    else
        scatter!(ax, xs, ys, label = label)
    end

    # also plot samples if given
    scatter_y = rand(Distributions.Normal(0, 0.02), length(samples))
    if isempty(label_samples)
        scatter!(ax, samples, scatter_y)
    else
        scatter!(ax, samples, scatter_y, label = label_samples)
    end
    # label and color models where the ecs based performance weight deviates much from the historical based
    for (i, s) in enumerate(selected_samples)
        scatter!(
            ax,
            s,
            scatter_y[i],
            label = "$(selected_names[i])",
            color = colors[i],
            markersize = markersize,
        )
    end
    axislegend(labelsize = label_size, nbanks = ncols_leg)
    return f_pdf
end


function plotExpectedECS(
    ecs_data::AbstractArray,
    ws_prior::AbstractArray,
    ws_posterior::AbstractArray;
    ws_prior2::AbstractArray = [],
    ws_posterior2::AbstractArray = [],
    target_distr_x::Union{Nothing,AbstractArray} = nothing,
    target_distr_y::Union{Nothing,AbstractArray} = nothing,
    plot_as_row::Bool = true,
    chain = 1,
    titles::AbstractArray{String} = [],
    fig_size::Union{Tuple,Nothing} = nothing,
    pos_legend::Symbol = :rt,
    y_individual_vals::Number = 0,
    marker_size_models::Number = 30,
    add_legend::Bool = true,
    frame_visible::Bool = true,
    xlims::Union{Tuple,Nothing} = nothing,
    ylims::Union{Tuple,Nothing} = nothing,
    ps_legend::Tuple = (20, 20),
    color_prior::Union{Symbol,RGB{Float32},Nothing} = :darkblue,
    color_posterior::Union{Symbol,RGB{Float32},Nothing} = :darkgreen,
    color_mmm::Union{Symbol,RGB{Float32},Nothing} = :red,
    color_target_distr::Union{Symbol,RGB{Float32},Nothing} = :black,
    alpha_densities::Number = 0.5,
)
    # Plot expected ECS for m*-models using prior weights
    second_distr = !isempty(ws_prior2) || !isempty(ws_posterior2)
    plots = Vector(undef, 5)
    labels = Vector(undef, 5)
    f = isnothing(fig_size) ? Figure() : Figure(size = fig_size)
    rows = plot_as_row ? [1, 1] : [1, 2]
    cols = plot_as_row ? [1, 2] : [1, 1]
    y_label = "Density"
    ax = Axis(
        f[rows[1], cols[1]],
        xlabel = "ECS",
        ylabel = y_label,
        title = titles[1],
        xticks = 1:0.5:6,
        titlefont = :regular,
    )
    Label(
        f[rows[1], cols[1], TopLeft()],
        "a";
        fontsize = 12,
        font = :bold,
        padding = (10, 0, 10, 0),
    )
    # Plot prior 1
    if !isempty(ws_prior)
        mstar_ecs_prior =
            chain == 0 ? ws_prior * ecs_data : ws_prior[:, :, chain] * ecs_data
        m1 = Makie.density!(
            ax,
            mstar_ecs_prior,
            color = (color_prior, alpha_densities),
            label = L"$M_*$ with Prior Weights",
        )
        m11 = Makie.scatter!(
            ax,
            stats.mean(mstar_ecs_prior),
            y_individual_vals,
            marker = '*',
            markersize = 1.5 * marker_size_models,
            color = color_prior,
            label = L"$M_*$ with Prior Weights",
        )
        plots[1] = [m1, m11]
        labels[1] = L"$M_*$ with Prior Weights"
    end
    # Plot Posterior distribution 1
    if !isempty(ws_posterior)
        mstar_ecs_posterior =
            chain == 0 ? ws_posterior * ecs_data : ws_posterior[:, :, chain] * ecs_data
        m5 = Makie.density!(
            ax,
            mstar_ecs_posterior,
            color = (color_posterior, alpha_densities),
            label = L"$M_*$ with Posterior Weights",
        )
        m51 = Makie.scatter!(
            ax,
            stats.mean(mstar_ecs_posterior),
            y_individual_vals,
            marker = '*',
            markersize = 1.5 * marker_size_models,
            color = color_posterior,
            label = L"$M_*$ with Posterior Weights",
        )
        plots[2] = [m5, m51]
        labels[2] = L"$M_*$ with Posterior Weights"
    end
    n = length(ecs_data)
    # Plot individual models 1
    for (i, val) in enumerate(ecs_data)
        m2 = Makie.scatter!(
            ax,
            val,
            y_individual_vals,
            color = :darkgrey,
            marker = '*',
            markersize = marker_size_models,
            label = "Individual models",
        )
        if i == n
            plots[4] = m2
            labels[4] = "Individual models"
        end
    end
    m3 = Makie.scatter!(
        ax,
        stats.mean(ecs_data),
        y_individual_vals,
        marker = '*',
        markersize = marker_size_models,
        label = "MMM",
        color = color_mmm,
    )
    plots[3] = m3
    labels[3] = "MMM"

    # Plot target distribution 1
    if !isnothing(target_distr_x) && !isnothing(target_distr_y)
        m4 = Makie.lines!(
            ax,
            target_distr_x,
            target_distr_y,
            label = "Target distribution",
            color = color_target_distr,
        )
        plots[5] = m4
        labels[5] = "Target distribution"
    end
    if second_distr
        t = length(titles) == 1 ? "" : titles[2]
        ax1 = Axis(
            f[rows[2], cols[2]],
            xlabel = "ECS",
            ylabel = y_label,
            title = t,
            xticks = 1:0.5:6,
            titlefont = :regular,
        )
        Label(
            f[rows[2], cols[2], TopLeft()],
            "b";
            fontsize = 12,
            font = :bold,
            padding = (10, 0, 10, 0),
        )
        if !isempty(ws_prior2) # Prior distribution 2
            mstar_ecs_prior =
                chain == 0 ? ws_prior2 * ecs_data : ws_prior2[:, :, chain] * ecs_data
            Makie.density!(
                ax1,
                mstar_ecs_prior,
                color = (color_prior, alpha_densities),
                label = L"$M_*$ with Prior Weights",
            )
            Makie.scatter!(
                ax1,
                stats.mean(mstar_ecs_prior),
                y_individual_vals,
                marker = '*',
                markersize = 1.5 * marker_size_models,
                color = color_prior,
                label = L"$M_*$ with Prior Weights",
            )
        end
        if !isnothing(xlims)
            Makie.xlims!(ax1, xlims...)
        end
        if !isnothing(ylims)
            Makie.ylims!(ax1, ylims...)
        end
        if !isempty(ws_posterior2) # Posterior distribution 2
            mstar_ecs_posterior2 =
                chain == 0 ? ws_posterior2 * ecs_data :
                ws_posterior2[:, :, chain] * ecs_data
            Makie.density!(
                ax1,
                mstar_ecs_posterior2,
                color = (color_posterior, alpha_densities),
                label = L"$M_*$ with Posterior Weights",
            )
            Makie.scatter!(
                ax1,
                stats.mean(mstar_ecs_posterior2),
                y_individual_vals,
                marker = '*',
                markersize = 1.5 * marker_size_models,
                color = color_posterior,
                label = L"$M_*$ with Posterior Weights",
            )
        end
        # Individual Models 2
        Makie.scatter!(
            ax1,
            stats.mean(ecs_data),
            y_individual_vals,
            marker = '*',
            markersize =  markersize = marker_size_models ,
            label = "MMM",
            color = color_mmm,
        )
        for val in ecs_data
            Makie.scatter!(
                ax1,
                val,
                y_individual_vals,
                color = :darkgrey,
                marker = '*',
                markersize = marker_size_models,
                label = "Individual models",
            )
        end
        # Target distribution 2
        if !isnothing(target_distr_x) && !isnothing(target_distr_y)
            Makie.lines!(
                ax1,
                target_distr_x,
                target_distr_y,
                label = "Target distribution",
                color = color_target_distr,
            )
        end
    end
    if add_legend && second_distr
        if plot_as_row
            Legend(
                f[2, :],
                plots,
                labels,
                framevisible = frame_visible,
                orientation = :horizontal,
                nbanks = 2,
                merge = true,
                patchsize = ps_legend,
            )
            rowsize!(f.layout, 2, Relative(0.1))
        else
            Legend(
                f[:, 2],
                plots,
                labels,
                framevisible = frame_visible,
                orientation = :vertical,
                merge = true,
                patchsize = ps_legend,
            )
            colsize!(f.layout, 2, Relative(0.1))
        end
    elseif add_legend
        axislegend(ax, merge = true, position = pos_legend, framevisible = frame_visible)
    end
    if !isnothing(xlims)
        Makie.xlims!(ax, xlims...)
    end
    if !isnothing(ylims)
        Makie.ylims!(ax, ylims...)
    end
    return f
end


"""
    plotMapGrid!(fig::Figure, data_arrays::Vector{<:AbstractArray}, titlesVector{String}, nrows::Int, ncols::Int;)

Plot a grid of maps using `mwp.plotValsOnMap!`. Data is filled rowwise.

By default a single colorbar is added across all rows to the right of the plot. A good figure
size is (400 * ncols, 350 * nrows) with fontsize 16.

# Arguments

  - fig:Figure:
  - data_arrays::Vector{<:AbstractArray}:
  - titles::Vector{String}:
  - nrows::Int:
  - ncols::Int:
  - add_sep_colorbars::Bool: (default: false) if true, seperate colorbar per row (default) or column (set `sep_colorbar=:col`)
  - sep_colorbar::Symbol: one of :row (default), :col
  - fontsize::Int = 14
  - legend_labels::AbstractArray{String} = [""],
  - colormap = nothing
  - colorrange = nothing
  - color_maps::Union{AbstractVector, Nothing} = nothing
  - color_ranges::Union{AbstractVector{<:Tuple}, Nothing} = nothing
  - xlabel::String = "Longitude"
  - ylabel::String = "Latitude"
  - xlabel_rotate::Number = 0
  - xticks::Union{AbstractArray, Nothing} = nothing
  - yticks::Union{AbstractArray, Nothing} = nothing
  - main_title::String = ""
  - east_west_labels::Bool = false
  - alpha::Number = 0.8
  - hidedecorations::Bool = false
  - colorbar_size::Int = 15
"""
function plotMapGrid!(
    fig::Figure,
    data_arrays::Vector{<:AbstractArray},
    titles::Vector{String},
    nrows::Int,
    ncols::Int;
    add_sep_colorbars::Bool = false,
    sep_colorbar::Symbol = :row,
    fontsize::Int = 14,
    legend_labels::AbstractArray{String} = [""],
    colormap = nothing,
    colorrange = nothing,
    color_maps::Union{AbstractVector,Nothing} = nothing,
    color_ranges::Union{AbstractVector{<:Tuple},Nothing} = nothing,
    xlabel::String = "Longitude",
    ylabel::String = "Latitude",
    xlabel_rotate::Number = 0,
    xticks::Union{AbstractArray,Nothing} = nothing,
    yticks::Union{AbstractArray,Nothing} = nothing,
    main_title::String = "",
    main_title_size = 18,
    east_west_labels::Bool = false,
    alpha::Number = 0.8,
    hidedecorations::Bool = false,
    colorbar_size::Int = 15,
)
    @assert length(data_arrays) == length(titles) "data_arrays and titles must have the same length"
    @assert length(data_arrays) <= nrows * ncols "more arrays than subplot positions"
    if length(data_arrays) > nrows * ncols
        error(
            "The given number of rows ($nrows) and columns ($ncols) is not sufficient for given data ($(length(data_arrays)) subplots)",
        )
    end
    # Compute shared color range across all panels if requested
    # data is filled row-wise
    rows = [div(i - 1, ncols) + 1 for i in eachindex(data_arrays)]
    cols = [mod(i - 1, ncols) + 1 for i in eachindex(data_arrays)]

    # color range must always be the same for every subplot, to get a meaningful shared colorbar (across rows, columns or all subplots)
    # similarly, the colormap must be selected once across rows, columns or all subplots:
    if add_sep_colorbars
        clip_vals_colorbar = !isnothing(color_ranges) || !isnothing(colorrange)
        n = sep_colorbar == :col ? ncols : nrows
        entries = sep_colorbar == :col ? cols : rows
        if !isnothing(color_ranges) && length(color_ranges) != n
            error(
                "length of colorranges must be equal to number of nb. of columns (sep_colorbar == :col) or rows (sep_colorbar == :row)",
            )
        elseif !isnothing(colorrange)
            color_ranges = fill(colorrange, n)
        end
        if !isnothing(color_maps) && length(color_maps) != n
            error(
                "length of colormaps must be equal to number of nb. of columns (sep_colorbar == :col) or rows (sep_colorbar == :row)",
            )
        elseif !isnothing(colormap)
            color_maps = fill(colormap, n)
        end

        fill_colorranges = isnothing(color_ranges)
        fill_colormaps = isnothing(color_maps)
        if fill_colorranges
            color_ranges = Vector(undef, n)
        end
        if fill_colormaps
            color_maps = Vector(undef, n)
        end
        if fill_colorranges || fill_colormaps
            for idx = 1:n
                indices = findall(entries .== idx)
                vals = Iterators.filter(
                    x -> !ismissing(x) && !isnan(x),
                    Iterators.flatten(vec.(parent.(data_arrays[indices]))),
                )
                if fill_colorranges
                    color_ranges[idx] = extrema(vals)
                end
                if fill_colormaps
                    color_maps[idx] = mapValsToColorScheme(vals)
                end
            end
        end
    else
        # single colorbar across all subplots
        clip_vals_colorbar = !isnothing(colorrange)
        vals = Iterators.filter(
            x -> !ismissing(x) && !isnan(x),
            Iterators.flatten(vec.(parent.(data_arrays))),
        )
        if isnothing(colorrange)
            colorrange = extrema(vals)
        end
        if isnothing(colormap)
            colormap = mapValsToColorScheme(vals)
        end
    end

    axes = Vector(undef, length(data_arrays))
    plots = Vector(undef, length(data_arrays))
    for (i, (data, title)) in enumerate(zip(data_arrays, titles))
        row, col = rows[i], cols[i]
        if all(x -> ismissing(x) || isnan(x), data)
            continue
        end
        if add_sep_colorbars
            cr = sep_colorbar==:col ? color_ranges[col] : color_ranges[row]
            cm = sep_colorbar==:col ? color_maps[col] : color_maps[row]
        else
            cr = colorrange
            cm = colormap
        end
        ax, plt = plotValsOnMap!(
            fig[row, col],
            data,
            title;
            color_range = cr,
            color_map = cm,
            add_colorbar = false,
            fontsize,
            xlabel,
            ylabel,
            xlabel_rotate,
            xticks,
            yticks,
            east_west_labels,
            alpha,
            hidedecorations,
            colorbar_size,
        )
        axes[i] = ax
        plots[i] = plt
    end

    if !isempty(main_title)
        Label(fig[0, :], main_title, fontsize = main_title_size, font = :bold)
    end
    # Add Colorbar(s):
    if add_sep_colorbars
        n = sep_colorbar == :col ? ncols : nrows
        for idx = 1:n
            legend_label =
                length(legend_labels) == 1 ? legend_labels[1] : legend_labels[idx]
            if sep_colorbar == :col
                addColorBar(
                    fig[nrows+1, idx],
                    color_maps[idx],
                    color_ranges[idx],
                    :b;
                    fontsize,
                    legend_label,
                    clip_vals_colorbar,
                )
            else
                addColorBar(
                    fig[idx, ncols+1],
                    color_maps[idx],
                    color_ranges[idx],
                    :r;
                    fontsize,
                    legend_label,
                    clip_vals_colorbar,
                )
            end
        end
    else
        addColorBar(
            fig[1:nrows, ncols+1],
            colormap,
            colorrange,
            :r;
            fontsize,
            legend_label = legend_labels[1],
            clip_vals_colorbar,
        )
    end

    # make all plot columns equal width
    for c = 1:ncols
        colsize!(fig.layout, c, Relative(0.9 / ncols))
    end
    # make all rows equal height
    for r = 1:nrows
        rowsize!(fig.layout, r, Aspect(1, 0.7))  # width:height ratio per cell
    end
    # and colorbar column/row narrower
    if !add_sep_colorbars || (add_sep_colorbars && sep_colorbar == :row)
        colsize!(fig.layout, ncols + 1, Fixed(30))
    else
        rowsize!(fig.layout, nrows + 1, Fixed(30))
    end
    resize_to_layout!(fig)
    return axes
end


function plotZonalMean!(
    ax::Axis,
    data::YAXArray;
    color::Union{Symbol,Number} = :blue,
    colormap = :viridis,
    colorrange::Union{Nothing,Tuple} = nothing,
    label::Union{Nothing,String} = nothing,
    lw::Number = 1.5,
    ls::Symbol = :solid,
)
    latitudes = Array(data.lat)
    zonal_mean = Array(dropdims(stats.mean(data, dims = :lon), dims = :lon))
    p = Makie.lines!(
        ax,
        zonal_mean,
        latitudes;
        color = color,
        colormap = colormap,
        colorrange = isnothing(colorrange) ? automatic : colorrange,
        label = label,
        linewidth = lw,
        linestyle = ls,
    )
    return p
end


function plotZonalMean(
    data::YAXArray,
    xlabel::String;
    color::Union{Symbol,Number} = :blue,
    colormap = :viridis,
    colorrange::Union{Nothing,Tuple} = nothing,
    ylabel::String = "Latitude",
    title::String = "",
    ticks_latitudes = -90:15:90,
    lw::Number = 1.5,
    ls::Symbol = :solid,
)
    latitudes_labels = latitude2NorthSouth.(ticks_latitudes)
    f = Figure()
    ax = Axis(
        f[1, 1],
        xlabel = xlabel,
        ylabel = ylabel,
        yticks = (ticks_latitudes, latitudes_labels),
        title = title,
    )
    p = plotZonalMean!(ax, data; color, colormap, colorrange, lw, ls)
    return p
end
