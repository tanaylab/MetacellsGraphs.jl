"""
Scatter graphs of a metacells repository.

A graph function fills in the data the graph is about, and nothing else. In particular it does not color the points.
The caller says how to color them in a second call, so that any property can be the color:

    graph = umap_graph(daf)
    fill_type!(points_colors_vector_fields(graph), daf)

The second call must name the same `axis` as the first. It needn't name the `entries`, since it fills the entries the
graph was named after. The same goes for the sizes of the points, and for anything else the graph leaves empty.
"""
module ScatterGraphs

export add_gene_gene_default_colors!
export add_gene_gene_default_sizes!
export gene_base_delta_correlations_graph
export gene_gene_graph
export put_hidden_entries_configuration!
export umap_graph

using DataAxesFormats
using SomeGraphs
using TanayLabUtilities

using ..DataSources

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
    )::PointsGraph

The expression of `x_gene` against `y_gene`, a point per each of the `entries` of the `axis`, on log scale. Both axes
use the same `log_base`. If it is `nothing`, both axes are linear. If `percent`, both axes show the fractions as
percents.

The `axis` can be any axis which has a `linear_fraction` per gene, typically `metacell` or `block`. A block is coarser,
so the same pair of genes shows fewer points and less scatter.

If `same_scale`, one unit has the same length on both axes. Both axes go from a fraction of 0 to the
`maximum_fraction`. A point above it is drawn at the edge, as an arrow pointing toward its real place. If the
`maximum_fraction` is `nothing`, the axes cover the data.

The hover of each point names its entry (titled by the `axis`) and gives both fractions.
"""
@documented function gene_gene_graph(
    daf::DafReader;
    axis::AbstractString = "metacell",
    x_gene::AbstractString,
    y_gene::AbstractString,
    entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
    gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
    log_base::Maybe{LogBase} = Log10Base,
    percent::Bool = true,
    same_scale::Bool = true,
    maximum_fraction::Maybe{Real} = MAXIMUM_GENE_FRACTION_FOR_GRAPHS,
)::PointsGraph
    graph = points_graph()
    graph.configuration.points_title = axis
    graph.configuration.same_scale = same_scale
    if maximum_fraction !== nothing
        for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
            scale.minimum = 0
            scale.maximum = maximum_fraction
        end
    end
    fill_gene_expression!(
        x_axis_vector_fields(graph),
        daf;
        gene = x_gene,
        axis,
        entries,
        gene_fraction_regularization,
        log_base,
        percent,
    )
    fill_gene_expression!(
        y_axis_vector_fields(graph),
        daf;
        gene = y_gene,
        axis,
        entries,
        gene_fraction_regularization,
        log_base,
        percent,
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
of each entry (see [`fill_type!`](@ref MetacellsGraphs.DataSources.fill_type!)). The `axis` must be the one the graph
was made for. If `type` isn't one of the type axes of the `axis` (see
[`get_type_axes`](@ref MetacellsGraphs.DataSources.get_type_axes)), the points are left uncolored.
"""
function add_gene_gene_default_colors!(graph::PointsGraph, daf::DafReader; axis::AbstractString = "metacell")::Nothing
    if "type" in get_type_axes(daf; axis)
        fill_type!(points_colors_vector_fields(graph), daf; axis)  # NOLINT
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
of cells of each entry (see [`fill_n_cells!`](@ref MetacellsGraphs.DataSources.fill_n_cells!)). The `axis` must be the
one the graph was made for. If the `daf` doesn't have the numbers of cells, the points are left unsized.
"""
function add_gene_gene_default_sizes!(graph::PointsGraph, daf::DafReader; axis::AbstractString = "metacell")::Nothing
    if has_vector(daf, axis, "n_cells")
        fill_n_cells!(points_sizes_vector_fields(graph), daf; axis)  # NOLINT
    end
    return nothing
end

"""
    umap_graph(
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
    )::PointsGraph

The 2D UMAP embedding, a point per each of the `entries` of the `axis`.

The `axis` can be any axis which has UMAP coordinates, typically `metacell` or `block`. A block is placed at the mean
position of its metacells, so the same embedding shows fewer points closer to its center.

The coordinates are the arbitrary output of the UMAP projection, so the axes are drawn without ticks or a grid. Only
which points are near which other points means anything.

The hover of each point names its entry (titled by the `axis`). It doesn't give the coordinates, which mean nothing on
their own.
"""
function umap_graph(
    daf::DafReader;
    axis::AbstractString = "metacell",
    entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
)::PointsGraph
    graph = points_graph()
    graph.configuration.points_title = axis
    fill_umap!(x_axis_vector_fields(graph), daf; coordinate = "x", axis, entries)
    fill_umap!(y_axis_vector_fields(graph), daf; coordinate = "y", axis, entries)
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
    )::PointsGraph

What the metacells did to one gene, a point per each of the `entries`: how much its correlation with the cells changed,
against how much of the gene there is to say anything about.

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
function gene_base_delta_correlations_graph(;
    daf::DafReader,
    base_daf::DafReader,
    gene::AbstractString,
    axis::AbstractString = "base_block",
    base_axis::AbstractString = "block",
    entries::Maybe{Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}} = nothing,
    gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
)::PointsGraph
    assert_same_entries(daf, base_daf; axis, base_axis)

    graph = points_graph()
    graph.configuration.points_title = axis
    put_hidden_entries_configuration!(graph.configuration)

    entities = points_entities(graph)
    fill_gene_correlation!(entities, base_daf; gene, axis, entries, title = "base correlation")
    fill_gene_correlation!(entities, daf; gene, axis, entries, title = "new correlation")
    fill_gene_correlation_change!(x_axis_vector_fields(graph), daf, base_daf; gene, axis, entries)
    fill_gene_expression!(
        y_axis_vector_fields(graph),
        base_daf;
        gene,
        axis = base_axis,
        entries,
        gene_fraction_regularization,
    )

    put_vector_mask_data!(entities, get_gene_is_correlated_vector(base_daf; gene, axis, entries))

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
function assert_same_entries(
    daf::DafReader,
    base_daf::DafReader;
    axis::AbstractString,
    base_axis::AbstractString,
)::Nothing
    @assert axis_vector(base_daf, "gene") == axis_vector(daf, "gene")
    @assert axis_vector(base_daf, base_axis) == axis_vector(daf, axis)
    return nothing
end

end  # module
