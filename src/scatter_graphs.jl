"""
Scatter graphs of a metacells repository.

A graph function fills in the data the graph is about, and nothing else. In particular it does not color the points.
The caller says how to color them in a second call, so that any property can be the color:

    graph = umap_graph(daf)
    daf_fill_type!(points_colors_vector_fields(graph), daf)

The second call must name the same `axis` as the first. It needn't name the `entries`, since it fills the entries the
graph was named after. The same goes for the sizes of the points, and for anything else the graph leaves empty.
"""
module ScatterGraphs

export add_differential_expression_default_sizes!
export add_gene_gene_default_colors!
export add_gene_gene_default_sizes!
export add_umap_default_sizes!
export differential_expression_graph
export gene_base_delta_correlations_graph
export gene_gene_graph
export put_differential_expression_configuration!
export put_differential_expression_values!
export put_hidden_entries_configuration!
export umap_graph

using DataAxesFormats
using DataFrames
using Metacells
using SomeGraphs
using TanayLabUtilities

using ..DataSources

import ..DataSources.given_keywords
import ..DataSources.memoized

"""
    gene_gene_graph(
        daf::DafReader;
        axis::AbstractString = "metacell",
        x_gene::AbstractString,
        y_gene::AbstractString,
        entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
        gene_fraction_regularization::Real = $(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
        log_base::Maybe{LogBase} = Log10Base,
        percent::Bool = true,
        same_scale::Bool = true,
        maximum_fraction::Maybe{Real} = $(MAXIMUM_GENE_FRACTION_FOR_GRAPHS),
        figure_title::Maybe{AbstractString} = nothing,
    )::PointsGraph

The expression of `x_gene` against `y_gene`, a point per each of the `entries` of the `axis`, on log scale. Both axes
use the same `log_base`. If it is `nothing`, both axes are linear. If `percent`, both axes show the fractions as
percents. The `figure_title` (if any) is the title of the whole graph.

The `axis` can be any axis which has a `linear_fraction` per gene, typically `metacell` or `block`. A block is coarser,
so the same pair of genes shows fewer points and less scatter.

If `same_scale`, one unit has the same length on both axes. Both axes go from a fraction of 0 to the
`maximum_fraction`. A point above it is drawn at the edge, as an arrow pointing toward its real place. If the
`maximum_fraction` is `nothing`, the axes cover the data.

The hover of each point names its entry (titled by the `axis`) and gives both fractions.
"""
@documented Base.@nospecializeinfer function gene_gene_graph(
    @nospecialize(daf::DafReader);
    axis::AbstractString = "metacell",
    @nospecialize(x_gene::AbstractString),
    @nospecialize(y_gene::AbstractString),
    @nospecialize(entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    percent::Bool = true,
    same_scale::Bool = true,
    maximum_fraction::Maybe{Real} = MAXIMUM_GENE_FRACTION_FOR_GRAPHS,
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::PointsGraph
    graph = points_graph(; figure_title)
    graph.configuration.points_title = axis
    graph.configuration.same_scale = same_scale
    if maximum_fraction !== nothing
        for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
            scale.minimum = 0
            scale.maximum = maximum_fraction
        end
    end
    daf_fill_gene_expression!(
        x_axis_vector_fields(graph),
        daf;
        gene = x_gene,
        axis,
        gene_fraction_regularization,
        log_base,
        percent,
        given_keywords(; entries)...,
    )
    daf_fill_gene_expression!(
        y_axis_vector_fields(graph),
        daf;
        gene = y_gene,
        axis,
        gene_fraction_regularization,
        log_base,
        percent,
        given_keywords(; entries)...,
    )
    return graph
end

"""
    add_gene_gene_default_colors!(
        graph::PointsGraph,
        daf::DafReader;
        axis::AbstractString = "metacell",
    )::Nothing

Add the default colors of the points (the entries of the `axis`) of a [`gene_gene_graph`](@ref) of the `daf`: the type
of each entry (see [`daf_fill_type!`](@ref MetacellsGraphs.DataSources.daf_fill_type!)). The `axis` must be the one the
graph was made for. If `type` isn't one of the type axes of the `axis` (see
[`daf_get_type_axes`](@ref MetacellsGraphs.DataSources.daf_get_type_axes)), the points are left uncolored.
"""
Base.@nospecializeinfer function add_gene_gene_default_colors!(
    graph::PointsGraph,
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
)::Nothing
    if "type" in daf_get_type_axes(daf; axis)
        daf_fill_type!(points_colors_vector_fields(graph), daf; axis, type_property = "type")
    end
    return nothing
end

"""
    add_gene_gene_default_sizes!(
        graph::PointsGraph,
        daf::DafReader;
        axis::AbstractString = "metacell",
    )::Nothing

Add the default sizes of the points (the entries of the `axis`) of a [`gene_gene_graph`](@ref) of the `daf`: the number
of cells of each entry (see [`daf_fill_n_cells!`](@ref MetacellsGraphs.DataSources.daf_fill_n_cells!)). The `axis`
must be the one the graph was made for. If the `daf` doesn't have the numbers of cells, the points get the fixed size of
the entries of the `axis` (see
[`METACELL_POINT_SIZE_FOR_GRAPHS`](@ref MetacellsGraphs.DataSources.METACELL_POINT_SIZE_FOR_GRAPHS) and
[`BLOCK_POINT_SIZE_FOR_GRAPHS`](@ref MetacellsGraphs.DataSources.BLOCK_POINT_SIZE_FOR_GRAPHS)).
"""
Base.@nospecializeinfer function add_gene_gene_default_sizes!(
    graph::PointsGraph,
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
)::Nothing
    add_entries_default_sizes!(graph, daf; axis)
    return nothing
end

"""
    add_umap_default_sizes!(
        graph::PointsGraph,
        daf::DafReader;
        axis::AbstractString = "metacell",
    )::Nothing

Add the default sizes of the points (the entries of the `axis`) of a [`umap_graph`](@ref) of the `daf`, as
[`add_gene_gene_default_sizes!`](@ref) does: the number of cells of each entry, or, if the `daf` doesn't have them, the
fixed size of the entries of the `axis`.
"""
Base.@nospecializeinfer function add_umap_default_sizes!(
    graph::PointsGraph,
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
)::Nothing
    add_entries_default_sizes!(graph, daf; axis)
    return nothing
end

# Size the points of a graph with a point per entry of the `axis` by the number of cells of each entry, or, if the `daf`
# doesn't have them, by the fixed size of the entries of the `axis`.
Base.@nospecializeinfer function add_entries_default_sizes!(
    graph::PointsGraph,
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
)::Nothing
    sizes = points_sizes_vector_fields(graph)
    if has_vector(daf, axis, "n_cells")
        daf_fill_n_cells!(sizes, daf; axis)
    else
        # `axis_point_size` compares the `axis` to the names of the axes, so it specializes on it.
        point_size = Core.invokelatest(axis_point_size, axis)::Int  # NOFLOSS
        put_fixed_size_configuration!(sizes; size = point_size)
    end
    return nothing
end

# The fixed size of the points of a graph with a point per entry of the `axis`.
function axis_point_size(axis::AbstractString)::Int
    if axis == "metacell"
        return METACELL_POINT_SIZE_FOR_GRAPHS
    elseif axis == "block"
        return BLOCK_POINT_SIZE_FOR_GRAPHS
    elseif axis == "gene"
        return GENE_POINT_SIZE_FOR_GRAPHS
    else
        throw(ArgumentError("no default point size for the axis: $(axis)"))
    end
end

"""
    add_differential_expression_default_sizes!(graph::PointsGraph)::Nothing

Add the default sizes of the points (the genes) of a [`differential_expression_graph`](@ref): the fixed size of genes
(see [`GENE_POINT_SIZE_FOR_GRAPHS`](@ref MetacellsGraphs.DataSources.GENE_POINT_SIZE_FOR_GRAPHS)), since such a graph
has many points. To size the genes by data instead, fill their sizes (e.g. by their UMIs pooled over both groups, see
[`daf_fill_pooled_UMIs!`](@ref MetacellsGraphs.DataSources.daf_fill_pooled_UMIs!)).
"""
function add_differential_expression_default_sizes!(graph::PointsGraph)::Nothing
    put_fixed_size_configuration!(points_sizes_vector_fields(graph); size = GENE_POINT_SIZE_FOR_GRAPHS)
    return nothing
end

"""
    differential_expression_graph(
        daf::DafReader;
        axis::AbstractString = "metacell",
        x_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        y_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        x_title::AbstractString = "X",
        y_title::AbstractString = "Y",
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = daf_get_is_marker_vector(daf),
        gene_fraction_regularization::Real = $(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
        log_base::LogBase = Log10Base,
        percent::Bool = true,
        same_scale::Bool = true,
        maximum_fraction::Maybe{Real} = $(MAXIMUM_GENE_FRACTION_FOR_GRAPHS),
        band_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
        min_significant_gene_UMIs::Integer = $(MIN_SIGNIFICANT_GENE_UMIS),
        max_q_value::Real = 0.05,
        labels_count::Integer = 10,
        figure_title::Maybe{AbstractString} = nothing,
    )::PointsGraph

The expression of the `genes` in two groups of entries of the `axis`, a point per gene: its fraction in the `x_entries`
against its fraction in the `y_entries`, on log scale. The `x_title` and the `y_title` name the two groups. The
`figure_title` (if any) is the title of the whole graph.

This gets the report of the `daf` by
[`daf_get_differential_expression_report`](@ref MetacellsGraphs.DataSources.daf_get_differential_expression_report) (see
there for the groups, the `genes`, the `gene_fraction_regularization` and the `min_significant_gene_UMIs`). Its genes
are the points. The fraction of each gene in each group is its coordinate (see
[`daf_fill_pooled_fraction!`](@ref MetacellsGraphs.DataSources.daf_fill_pooled_fraction!)), shown as a percent if
`percent`. The hover of each gene gives its UMIs in each group (see
[`daf_fill_pooled_UMIs!`](@ref MetacellsGraphs.DataSources.daf_fill_pooled_UMIs!)). Then it shows the comparison by
[`put_differential_expression_values!`](@ref), adds whether each gene is lateral to its hover (see
[`daf_fill_is_lateral!`](@ref MetacellsGraphs.DataSources.daf_fill_is_lateral!)), and lays out the graph by
[`put_differential_expression_configuration!`](@ref) (see there for the rest). If none of the `genes` has enough UMIs to
be shown, this is an error rather than an empty graph.

Unlike the other graphs here, this one colors its points: whether each gene differs significantly between the groups is
part of what the graph is about.
"""
@documented Base.@nospecializeinfer function differential_expression_graph(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(x_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
    @nospecialize(y_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
    @nospecialize(x_title::AbstractString = "X"),
    @nospecialize(y_title::AbstractString = "Y"),
    @nospecialize(
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = daf_get_is_marker_vector(daf)
    ),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    log_base::LogBase = Log10Base,
    percent::Bool = true,
    same_scale::Bool = true,
    @nospecialize(maximum_fraction::Maybe{Real} = MAXIMUM_GENE_FRACTION_FOR_GRAPHS),
    @nospecialize(band_fold::Maybe{Real} = SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
    @nospecialize(min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS),
    @nospecialize(max_q_value::Real = 0.05),
    @nospecialize(labels_count::Integer = 10),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::PointsGraph
    report = daf_get_differential_expression_report(
        daf;
        axis,
        x_entries,
        y_entries,
        genes,
        gene_fraction_regularization,
        min_significant_gene_UMIs,
    )
    if nrow(report) == 0
        throw(
            ArgumentError(
                "none of the genes has $(min_significant_gene_UMIs) UMIs in the X and Y entries of the $(axis)\n" *
                "of the daf data: $(daf.name)",
            ),
        )
    end

    graph = points_graph(; figure_title)
    entities = points_entities(graph)
    report_genes = report[!, "gene"]
    @barrier begin
        for (title, entries) in ((x_title, x_entries), (y_title, y_entries))
            daf_fill_pooled_UMIs!(
                entities,
                daf;
                pooled_axis = axis,
                pooled_entries = entries,
                entries = report_genes,
                title = "$(title) UMIs",
            )
        end
        for (sinks, title, entries) in
            ((x_axis_vector_fields(graph), x_title, x_entries), (y_axis_vector_fields(graph), y_title, y_entries))
            daf_fill_pooled_fraction!(
                sinks,
                daf;
                pooled_axis = axis,
                pooled_entries = entries,
                entries = report_genes,
                gene_fraction_regularization,
                percent,
                log_base,
                title = percent ? "$(title) percent" : "$(title) fraction",
            )
        end
    end
    put_differential_expression_values!(graph, report; max_q_value, band_fold, labels_count)
    daf_fill_is_lateral!(entities, daf; axis = "gene")
    put_differential_expression_configuration!(
        graph.configuration;
        x_title,
        y_title,
        gene_fraction_regularization,
        log_base,
        percent,
        same_scale,
        maximum_fraction,
        band_fold,
    )
    return graph
end

"""
    put_differential_expression_values!(
        graph::PointsGraph,
        report::DataFrame;
        max_q_value::Real = 0.05,
        band_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
        labels_count::Integer = 10,
    )::Nothing

Put the comparison of the two groups of a differential expression `report` (see
[`daf_get_differential_expression_report`](@ref MetacellsGraphs.DataSources.daf_get_differential_expression_report))
into the `graph`, a point per gene, named after the gene: the color of each gene, the labels of some of the genes, and
the fold and the q value of each gene in its hover. The coordinates of the genes (their fractions in the two groups) and
the rest of their hovers come from other data sources (see [`differential_expression_graph`](@ref)).

The color of a gene says whether it is significant. A gene is significant if its q value is below the `max_q_value`
and the absolute value of its fold is at least the `band_fold` (log base 2), that is, if it lies outside the bands of
[`put_differential_expression_configuration!`](@ref). If the `band_fold` is `nothing`, the q value alone decides. A
gene which isn't significant is grey. A significant gene is blue if it is lateral, and red otherwise. The legend's
title states the rule (e.g. `q < 0.05, fold >= 8x`), and its entries are `not significant`, `significant (lateral)`
and `significant (pertinent)`. If none of the genes is lateral, the red genes are just `significant`. The red genes are
drawn on top of the blue ones, which are drawn on top of the grey ones.

The `labels_count` significant genes with the highest folds are labeled by their names, and so are the `labels_count`
significant genes with the lowest folds. Each label points away from the rising diagonal of the shown data (see
`SomeGraphs`' `LabelDirection`).

The hover of a gene gets its fold, shown as the ratio of its fraction in Y to its fraction in X followed by its exponent
in base 2, and its q value.
"""
function put_differential_expression_values!(
    graph::PointsGraph,
    report::DataFrame;
    max_q_value::Real = 0.05,
    band_fold::Maybe{Real} = SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS,
    labels_count::Integer = 10,
)::Nothing
    @assert max_q_value > 0
    @assert band_fold === nothing || band_fold >= 0
    @assert labels_count >= 0
    Core.invokelatest(
        put_differential_expression_columns!,
        graph;
        gene_names = report[!, "gene"],
        fold_per_gene = report[!, "fold"],
        q_value_per_gene = report[!, "q_value"],
        is_lateral_per_gene = report[!, "is_lateral"],
        max_q_value,
        band_fold,
        labels_count,
    )::Nothing
    return nothing
end

# Put the columns of a differential expression report into the `graph` (see `put_differential_expression_values!`). A
# function barrier for the columns' types.
function put_differential_expression_columns!(
    graph::PointsGraph;
    gene_names::AbstractVector{<:AbstractString},
    fold_per_gene::AbstractVector{<:Real},
    q_value_per_gene::AbstractVector{<:Real},
    is_lateral_per_gene::AbstractVector{Bool},
    max_q_value::Real,
    band_fold::Maybe{Real},
    labels_count::Integer,
)::Nothing
    entities = points_entities(graph)
    put_vector_names_data!(entities, gene_names)
    ratio_per_gene = memoized(put_differential_expression_values!, (fold_per_gene,), ()) do
        return exp2.(fold_per_gene)
    end
    put_vector_data!(
        entities,
        ratio_per_gene::AbstractVector{<:AbstractFloat};
        title = "fold",
        hover_format = log_hover_format(FOLD_HOVER_FORMAT_FOR_GRAPHS; log_base = Log2Base),
    )
    put_vector_data!(entities, q_value_per_gene; title = "q value", hover_format = scientific_format(; digits = 2))

    if band_fold === nothing
        significance_rule = "q < $(max_q_value)"
    else
        band_ratio = round(exp2(band_fold); sigdigits = 3)
        band_ratio_text = isinteger(band_ratio) ? string(Int(band_ratio)) : string(band_ratio)
        significance_rule = "q < $(max_q_value), fold >= $(band_ratio_text)x"
    end
    has_laterals = any(is_lateral_per_gene)
    insignificant = "not significant"
    lateral = "significant (lateral)"
    pertinent = has_laterals ? "significant (pertinent)" : "significant"

    significance_per_gene, label_direction_per_gene = significance_and_label_direction_per_gene(;
        fold_per_gene,
        q_value_per_gene,
        is_lateral_per_gene,
        max_q_value,
        band_fold,
        labels_count,
        insignificant,
        lateral,
        pertinent,
    )

    # SomeGraphs draws the categories in the order of the palette, so the last ones are drawn on top.
    if has_laterals
        palette =
            CategoricalPalette(; categories = [insignificant, lateral, pertinent], colors = ["grey", "blue", "red"])
    else
        palette = CategoricalPalette(; categories = [insignificant, pertinent], colors = ["grey", "red"])
    end

    colors = points_colors_vector_fields(graph)
    put_vector_data!(colors, significance_per_gene; is_hovered = false)
    put_category_configuration!(colors, palette; title = significance_rule)

    graph.data.points.label_directions = label_direction_per_gene

    return nothing
end

# The significance of each gene of a differential expression report (`insignificant`, `lateral` or `pertinent`), and the
# direction of its label (`nothing` if it isn't labeled). See `put_differential_expression_values!`. The same inputs
# give the same read-only vectors.
Base.@nospecializeinfer function significance_and_label_direction_per_gene(;
    @nospecialize(fold_per_gene::AbstractVector{<:Real}),
    @nospecialize(q_value_per_gene::AbstractVector{<:Real}),
    @nospecialize(is_lateral_per_gene::AbstractVector{Bool}),
    @nospecialize(max_q_value::Real),
    @nospecialize(band_fold::Maybe{Real}),
    @nospecialize(labels_count::Integer),
    @nospecialize(insignificant::AbstractString),
    @nospecialize(lateral::AbstractString),
    @nospecialize(pertinent::AbstractString),
)::Tuple{AbstractVector{String}, AbstractVector{Maybe{LabelDirection}}}
    inputs = (fold_per_gene, q_value_per_gene, is_lateral_per_gene)
    arguments = (max_q_value, band_fold, labels_count, insignificant, lateral, pertinent)
    significance_and_label_directions = memoized(significance_and_label_direction_per_gene, inputs, arguments) do
        if band_fold === nothing
            is_significant_per_gene = q_value_per_gene .< max_q_value
        else
            is_significant_per_gene = (q_value_per_gene .< max_q_value) .& (abs.(fold_per_gene) .>= band_fold)
        end
        significance_per_gene = String[
            if !is_significant
                insignificant
            elseif is_lateral
                lateral
            else
                pertinent
            end for (is_significant, is_lateral) in zip(is_significant_per_gene, is_lateral_per_gene)
        ]

        significant_indices = findall(is_significant_per_gene)
        fold_order = sortperm(fold_per_gene[significant_indices])
        n_labels_per_side = min(labels_count, length(significant_indices))
        label_direction_per_gene = Vector{Maybe{LabelDirection}}(nothing, length(fold_per_gene))
        for position in vcat(fold_order[1:n_labels_per_side], fold_order[(end - n_labels_per_side + 1):end])
            label_direction_per_gene[significant_indices[position]] = AwayFromRisingDiagonalDirection
        end

        return (significance_per_gene, label_direction_per_gene)
    end
    return significance_and_label_directions::Tuple{AbstractVector{String}, AbstractVector{Maybe{LabelDirection}}}
end

"""
    put_differential_expression_configuration!(
        configuration::PointsGraphConfiguration;
        x_title::AbstractString = "X",
        y_title::AbstractString = "Y",
        gene_fraction_regularization::Real = $(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
        log_base::LogBase = Log10Base,
        percent::Bool = true,
        same_scale::Bool = true,
        maximum_fraction::Maybe{Real} = $(MAXIMUM_GENE_FRACTION_FOR_GRAPHS),
        band_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
    )::Nothing

Show the genes put by [`put_differential_expression_values!`](@ref): their fractions in the X group on the `x` axis,
and in the Y group on the `y` axis. The axes are titled by the `x_title` and the `y_title`, followed by `percent` (if
`percent`) or `fraction`. Both show expression levels (see
[`put_expression_level_configuration!`](@ref MetacellsGraphs.DataSources.put_expression_level_configuration!)) on a
log scale of the `log_base`. The `same_scale` and the `maximum_fraction` are as in [`gene_gene_graph`](@ref).

Diagonal bands show how far the fraction of a gene in Y is from its fraction in X. A solid line is where they are equal.
Dashed lines are where Y is `2^band_fold` times X, and where it is `2^-band_fold` times X (the fold is in log base 2,
and the fractions are regularized, as in the report). If the `band_fold` is `nothing`, there are no bands.
"""
Base.@nospecializeinfer function put_differential_expression_configuration!(
    configuration::PointsGraphConfiguration;
    x_title::AbstractString = "X",
    y_title::AbstractString = "Y",
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    log_base::LogBase = Log10Base,
    percent::Bool = true,
    same_scale::Bool = true,
    maximum_fraction::Maybe{Real} = MAXIMUM_GENE_FRACTION_FOR_GRAPHS,
    band_fold::Maybe{Real} = SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS,
)::Nothing
    configuration.points_title = "gene"
    configuration.same_scale = same_scale
    for (axis_configuration, title) in ((configuration.x_axis, x_title), (configuration.y_axis, y_title))
        put_expression_level_configuration!(
            axis_configuration;
            gene_fraction_regularization,
            percent,
            title = percent ? "$(title) percent" : "$(title) fraction",
            log_base,
        )
        if maximum_fraction !== nothing
            axis_configuration.scale.minimum = 0
            axis_configuration.scale.maximum = maximum_fraction
        end
    end
    if band_fold !== nothing
        @assert band_fold > 0
        diagonal_bands = configuration.diagonal_bands
        diagonal_bands.low.offset = 2.0^-band_fold
        diagonal_bands.low.line.style = DashLine
        diagonal_bands.middle.offset = 1
        diagonal_bands.high.offset = 2.0^band_fold
    end
    return nothing
end

"""
    umap_graph(
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
        figure_title::Maybe{AbstractString} = nothing,
    )::PointsGraph

The 2D UMAP embedding, a point per each of the `entries` of the `axis`. The `figure_title` (if any) is the title of the
whole graph.

The `axis` can be any axis which has UMAP coordinates, typically `metacell` or `block`. A block is placed at the mean
position of its metacells, so the same embedding shows fewer points closer to its center.

The coordinates are the arbitrary output of the UMAP projection, so the axes are drawn without ticks or a grid. Only
which points are near which other points means anything.

The hover of each point names its entry (titled by the `axis`). It doesn't give the coordinates, which mean nothing on
their own.
"""
Base.@nospecializeinfer function umap_graph(
    @nospecialize(daf::DafReader);
    axis::AbstractString = "metacell",
    @nospecialize(entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::PointsGraph
    graph = points_graph(; figure_title)
    graph.configuration.points_title = axis
    daf_fill_umap!(x_axis_vector_fields(graph), daf; coordinate = "x", axis, given_keywords(; entries)...)
    daf_fill_umap!(y_axis_vector_fields(graph), daf; coordinate = "y", axis, given_keywords(; entries)...)
    return graph
end

"""
    gene_base_delta_correlations_graph(;
        daf::DafReader,
        base_daf::DafReader,
        gene::AbstractString,
        axis::AbstractString = "base_block",
        base_axis::AbstractString = "block",
        entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
        gene_fraction_regularization::Real = $(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
        figure_title::Maybe{AbstractString} = nothing,
    )::PointsGraph

What the metacells did to one gene, a point per each of the `entries`: how much its correlation with the cells changed,
against how much of the gene there is to say anything about. The `figure_title` (if any) is the title of the whole
graph.

Both repositories hold the correlations along the `axis`. The `base_daf` holds the expression along its `base_axis`
instead, because what is a base block there is also a block. The two must list the same names in the same order.

The `x` axis is the gene's correlation between the cells of the entry's neighborhood and their punctuated metacells,
minus what it is in the `base_daf`. A point right of zero is an entry whose metacells describe the gene better than the
base does. The `y` axis is how much of the gene the entry expresses, on log scale, since moving the correlation of a
gene which is barely there says less than moving one which is everywhere.

Only the entries whose base correlation is not zero are shown. A zero there is what a gene saying nothing about an
entry looks like, rather than a correlation which happens to be zero. A gene which says nothing about any entry has
nothing to show and is an error rather than an empty graph. The hidden entries stay in the data, masked, and do not
affect the ranges of the axes.

The hover of each point names its entry (titled by the `axis`) and gives both correlations, the change between them,
and the fraction of the gene.
"""
Base.@nospecializeinfer function gene_base_delta_correlations_graph(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(gene::AbstractString),
    axis::AbstractString = "base_block",
    @nospecialize(base_axis::AbstractString = "block"),
    @nospecialize(entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::PointsGraph
    assert_same_entries(; daf, base_daf, axis, base_axis)

    graph = points_graph(; figure_title)
    graph.configuration.points_title = axis
    put_hidden_entries_configuration!(graph.configuration)

    entities = points_entities(graph)
    given = given_keywords(; entries)
    daf_fill_gene_correlation!(entities, base_daf; gene, axis, title = "base correlation", given...)
    daf_fill_gene_correlation!(entities, daf; gene, axis, title = "new correlation", given...)
    sharpened_fill_gene_correlation_change!(x_axis_vector_fields(graph); daf, base_daf, gene, axis, given...)
    daf_fill_gene_expression!(
        y_axis_vector_fields(graph),
        base_daf;
        gene,
        axis = base_axis,
        gene_fraction_regularization,
        given...,
    )

    is_correlated_per_entry = daf_get_gene_is_correlated_vector(base_daf; gene, axis, given...)
    @barrier begin
        put_vector_mask_data!(entities, is_correlated_per_entry)
    end

    return graph
end

"""
    put_hidden_entries_configuration!(configuration::PointsGraphConfiguration)::Nothing

Exclude the hidden (masked) entries from the ranges of the axes, as
[`gene_base_delta_correlations_graph`](@ref) does.
"""
function put_hidden_entries_configuration!(configuration::PointsGraphConfiguration)::Nothing
    configuration.x_axis.scale.include_hidden = false
    configuration.y_axis.scale.include_hidden = false
    return nothing
end

# The `base_daf` must hold the same genes as the `daf`, and its `base_axis` the same entries as the `daf` `axis`.
Base.@nospecializeinfer function assert_same_entries(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(axis::AbstractString),
    @nospecialize(base_axis::AbstractString),
)::Nothing
    stored_base_genes = axis_vector(base_daf, "gene")
    stored_genes = axis_vector(daf, "gene")
    stored_base_entries = axis_vector(base_daf, base_axis)
    stored_entries = axis_vector(daf, axis)
    @barrier begin
        @assert stored_base_genes == stored_genes
        @assert stored_base_entries == stored_entries
    end
    return nothing
end

end  # module
