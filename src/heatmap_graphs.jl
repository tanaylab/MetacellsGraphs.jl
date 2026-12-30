"""
Heatmap graphs of a metacells repository.

A graph function fills in the data the graph is about, and nothing else. In particular it does not group, order or
annotate the columns. The caller says how, in a second call, so that any property can group, order or annotate:

    graph = daf_genes_heatmap_graph(daf; genes = daf_get_skeleton_gene_indices(daf))
    daf_fill_type!(columns_annotations_colors_vector_fields(graph; index = add_columns_annotation!(graph)), daf)
    daf_fill_block!(columns_groups_vector_data_fields(graph), daf)
    daf_fill_global_flow_order!(columns_order_by_vector_data_fields(graph), daf)

Grouping a level constrains the clustering to it and puts a gap between the groups. Subgroups (filled through
`columns_subgroups_vector_data_fields`) nest inside the groups, e.g. blocks inside types. A level given numbers is laid
out in the order of these numbers, and a level given names is laid out by the clustering. Ordering moves the clustered
entries as close to the order as the groups allow. Here each block stays together, and the blocks follow the flow
order of their types.

The second call must name the same `axis` as the first. It needn't name the `entries`, since it fills the entries the
graph was named after.

The usual annotations of each side are added by one call, e.g.
[`add_genes_heatmap_default_columns_annotations!`](@ref), so a script gets the same graph as the interactive form shows
by default.
"""
module HeatmapGraphs

export add_genes_heatmap_default_columns_annotations!
export add_genes_heatmap_default_rows_annotations!
export daf_genes_heatmap_graph
export put_genes_heatmap_configuration!

using DataAxesFormats
using SomeGraphs
using TanayLabUtilities

using ..DataSources
using ..MetacellsGraphsSchema

import ..DataSources.given_keywords
import ..MetacellsGraphsSchema.genes_heatmap_graph

"""
    daf_genes_heatmap_graph(
        daf::DafReader;
        axis::AbstractString = "metacell",
        genes::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
        entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
        rows_axis_title::Maybe{AbstractString} = "gene",
        columns_axis_title::Maybe{AbstractString} = axis,
        max_fold::Real = $(MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS),
        significant_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS),
        minimal_fold::Real = $(MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS),
        figure_title::Maybe{AbstractString} = nothing,
    )::HeatmapGraph

The expression of the `genes` in each of the `entries` of the `axis`, as the fold factor of the gene from its median
across the `entries`. The `figure_title` (if any) is the title of the whole graph. Unless the `significant_fold` is
`nothing`, the folds are pruned (see
[`daf_get_genes_fold_matrix`](@ref MetacellsGraphs.DataSources.daf_get_genes_fold_matrix)), and the genes with no
significant fold are hidden.

The genes are the rows and the entries are the columns; both are clustered. By default, the genes are the
[`TOP_MARKERS_COUNT_FOR_GRAPHS`](@ref) strongest markers (see
[`daf_get_top_marker_gene_indices`](@ref MetacellsGraphs.DataSources.daf_get_top_marker_gene_indices)), which requires
the `marker_rank` of the genes. Pick other genes with a data source such as
[`daf_get_skeleton_gene_indices`](@ref MetacellsGraphs.DataSources.daf_get_skeleton_gene_indices), and describe them in
the `figure_title`. Pick the entries with an entry mask (e.g.,
[`daf_get_is_in_categories_vector`](@ref MetacellsGraphs.DataSources.daf_get_is_in_categories_vector)). The axis titles
say what a row and a column are (`gene`, and the `axis`), whatever genes and entries are picked.

There are too many columns to label, so they are named in the hover of each cell instead. The rows are labelled.
"""
@documented Base.@nospecializeinfer function daf_genes_heatmap_graph(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(genes::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing),
    @nospecialize(entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing),
    @nospecialize(rows_axis_title::Maybe{AbstractString} = "gene"),
    @nospecialize(columns_axis_title::Maybe{AbstractString} = axis),
    @nospecialize(max_fold::Real = MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::HeatmapGraph
    if genes === nothing
        genes = daf_get_top_marker_gene_indices(daf; markers_count = TOP_MARKERS_COUNT_FOR_GRAPHS)
    end
    given = given_keywords(; entries)
    name_per_row = daf_get_axis_entries_vector(daf; axis = "gene", entries = genes)
    name_per_column = daf_get_axis_entries_vector(daf; axis, given...)
    fold_per_row_per_column = daf_get_genes_fold_matrix(daf; genes, axis, significant_fold, minimal_fold, given...)
    if significant_fold === nothing
        is_significant_per_row = nothing
    else
        is_significant_per_row =
            daf_get_is_significant_gene_vector(daf; genes, axis, significant_fold, minimal_fold, given...)
    end
    return @barrier begin
        genes_heatmap_graph(;
            name_per_row,
            name_per_column,
            fold_per_row_per_column,
            is_significant_per_row,
            rows_axis_title,
            columns_axis_title,
            colors_title = "fold from median",
            figure_title,
            max_fold,
        )
    end
end

"""
    put_genes_heatmap_configuration!(
        configuration::HeatmapGraphConfiguration;
        n_genes::Integer,
        n_entries::Integer,
        rows_axis_title::Maybe{AbstractString} = "gene",
        columns_axis_title::Maybe{AbstractString} = "metacell",
    )::Nothing

Lay out a heatmap of `n_genes` genes (the rows) by `n_entries` entries (the columns), as
[`daf_genes_heatmap_graph`](@ref) shows it. The rows are labelled and named by the `rows_axis_title`. There are too many
columns to label, so they are named only by the `columns_axis_title` and in the hover of each cell. Both sides are
clustered, except a side with a single entry, which has nothing to be ordered against. A side given values to order by
(e.g., `daf_fill_global_flow_order!(columns_order_by_vector_data_fields(graph), daf)`) is clustered, then moved as close
to that order as its clustering allows.
"""
function put_genes_heatmap_configuration!(
    configuration::HeatmapGraphConfiguration;
    n_genes::Integer,
    n_entries::Integer,
    rows_axis_title::Maybe{AbstractString} = "gene",
    columns_axis_title::Maybe{AbstractString} = "metacell",
)::Nothing
    configuration.origin = HeatmapTopLeft
    configuration.rows.title = rows_axis_title
    configuration.rows.tree_source = n_genes > 1 ? ClusteredTree : nothing
    configuration.columns.title = columns_axis_title
    configuration.columns.show_ticks = false
    configuration.columns.tree_source = n_entries > 1 ? ClusteredTree : nothing
    return nothing
end

"""
    add_genes_heatmap_default_rows_annotations!(graph::HeatmapGraph, daf::DafReader)::Nothing

Add the default annotations of the rows (the genes) of a [`daf_genes_heatmap_graph`](@ref) of the `daf`: whether each
gene is lateral (see [`daf_fill_is_lateral!`](@ref MetacellsGraphs.DataSources.daf_fill_is_lateral!)). An annotation
whose data the `daf` doesn't have is left out.
"""
Base.@nospecializeinfer function add_genes_heatmap_default_rows_annotations!(
    graph::HeatmapGraph,
    @nospecialize(daf::DafReader),
)::Nothing
    if has_vector(daf, "gene", "is_lateral")
        daf_fill_is_lateral!(rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)), daf)
    end
    return nothing
end

"""
    add_genes_heatmap_default_columns_annotations!(
        graph::HeatmapGraph,
        daf::DafReader;
        axis::AbstractString = "metacell",
    )::Nothing

Add the default annotations of the columns (the entries of the `axis`) of a [`daf_genes_heatmap_graph`](@ref) of the
`daf`: the type of each entry (see [`daf_fill_type!`](@ref MetacellsGraphs.DataSources.daf_fill_type!)). The `axis` must
be the one the graph was made for. An annotation whose data the `daf` doesn't have is left out: the type, if `type`
isn't one of the type axes of the `axis` (see
[`daf_get_type_axes`](@ref MetacellsGraphs.DataSources.daf_get_type_axes)).
"""
Base.@nospecializeinfer function add_genes_heatmap_default_columns_annotations!(
    graph::HeatmapGraph,
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
)::Nothing
    if "type" in daf_get_type_axes(daf; axis)
        daf_fill_type!(
            columns_annotations_colors_vector_fields(graph; index = add_columns_annotation!(graph)),
            daf;
            axis,
            type_property = "type",
        )
    end
    return nothing
end

# The old name of the builder, which takes the `daf` before its keywords, is a method of the constructor which took the
# name, so callers which use it keep working.
Base.@nospecializeinfer function genes_heatmap_graph(@nospecialize(daf::DafReader); keywords...)::HeatmapGraph
    return daf_genes_heatmap_graph(daf; keywords...)
end

end  # module
