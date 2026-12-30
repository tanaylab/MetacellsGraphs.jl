"""
Bar graphs of a metacells repository.

Unlike the other graphs, a graph here picks its own bars. It reads a report computed by `Metacells`, keeps the genes
worth showing, and draws the report's values about them. As with the other graphs, annotations are a second call, e.g.
[`add_changed_genes_default_annotations!`](@ref).
"""
module BarGraphs

export add_changed_genes_default_annotations!
export degraded_genes_graph
export improved_genes_graph
export put_changed_genes_configuration!

using DataAxesFormats
using DataFrames
using Metacells
using SomeGraphs
using TanayLabUtilities

using ..DataSources
using ..MetacellsGraphsSchema

import ..DataSources.get_top_changed_genes_report

"""
    improved_genes_graph(;
        daf::DafReader,
        base_daf::DafReader,
        genes_count::Integer = 30,
        regulators_count::Integer = 5,
        figure_title::Maybe{AbstractString} = nothing,
    )::SeriesBarsGraph

The `genes_count` genes whose correlation with their cells the metacells improved in the most of the base
neighborhoods, as a butterfly of the percentage of neighborhoods each degraded in (to the left) and improved in (to the
right). The `figure_title` (if any) is the title of the whole graph.

Everything drawn here is a column of
[`compute_gene_report`](@extref Metacells Metacells.AnalyzeGenes.compute_gene_report), which is what says when a gene
is improved or degraded in a base block and which regulators it moves with; the graph picks the genes worth showing
and draws them. A gene which is not a marker is not in the report and is therefore not shown.

The hover of each bar gives the percentage of base neighborhoods it shows. It then says how often the gene is in no
module at all in that side's base blocks, and which `regulators_count` regulators it is most often in a module with
there - that is, what the sharpening moved the gene with, where the bars say only how often it moved it. Each wing asks
about its own base blocks, so the two hovers of a gene name different regulators.

Lateral and regulator genes are shown like any other. The graph doesn't annotate them; that is a second call (see
[`add_changed_genes_default_annotations!`](@ref)). A lateral gene high in this graph is worth looking at: it is a gene
the analysis was told to ignore, which the metacells nevertheless describe better than the base does.
"""
Base.@nospecializeinfer function improved_genes_graph(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(genes_count::Integer = 30),
    @nospecialize(regulators_count::Integer = 5),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::SeriesBarsGraph
    return build_changed_genes_graph(; daf, base_daf, genes_count, regulators_count, by_improved = true, figure_title)
end

"""
    degraded_genes_graph(;
        daf::DafReader,
        base_daf::DafReader,
        genes_count::Integer = 30,
        regulators_count::Integer = 5,
        figure_title::Maybe{AbstractString} = nothing,
    )::SeriesBarsGraph

The `genes_count` genes whose correlation with their cells the metacells degraded in the most of the base
neighborhoods.

This is [`improved_genes_graph`](@ref) picking its genes by the other side, and reads the same way; the two graphs show
the same two series and differ only in which of them decides what is worth showing.
"""
Base.@nospecializeinfer function degraded_genes_graph(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(genes_count::Integer = 30),
    @nospecialize(regulators_count::Integer = 5),
    @nospecialize(figure_title::Maybe{AbstractString} = nothing),
)::SeriesBarsGraph
    return build_changed_genes_graph(; daf, base_daf, genes_count, regulators_count, by_improved = false, figure_title)
end

# The genes whose correlation changed the most, by either of the two directions. The graphs differ only in which
# direction picks them, and both show both, so they are one function.
Base.@nospecializeinfer function build_changed_genes_graph(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    genes_count::Integer,
    regulators_count::Integer,
    by_improved::Bool,
    @nospecialize(figure_title::Maybe{AbstractString}),
)::SeriesBarsGraph
    @assert genes_count > 0
    @assert regulators_count >= 0

    report = compute_gene_report(; daf, base_daf, regulators_count)
    shown_report = get_top_changed_genes_report(report; genes_count, by_improved)

    name_per_entry = gene_report_get_column_vector(shown_report; column = "gene")
    degraded_value_per_entry = gene_report_get_column_vector(shown_report; column = "deg_f")
    improved_value_per_entry = gene_report_get_column_vector(shown_report; column = "imp_f")
    degraded_regulators_hover_per_entry =
        gene_report_get_module_regulators_hovers(shown_report; prefix = "deg", side_name = "degraded", regulators_count)
    improved_regulators_hover_per_entry =
        gene_report_get_module_regulators_hovers(shown_report; prefix = "imp", side_name = "improved", regulators_count)
    return @barrier begin
        changed_genes_graph(;
            name_per_entry,
            degraded_value_per_entry,
            improved_value_per_entry,
            degraded_regulators_hover_per_entry,
            improved_regulators_hover_per_entry,
            value_axis_title = "base neighborhoods",
            bar_axis_title = "gene",
            figure_title,
        )
    end
end

"""
    put_changed_genes_configuration!(configuration::SeriesBarsGraphConfiguration)::Nothing

Lay out a butterfly of genes, as [`improved_genes_graph`](@ref) and [`degraded_genes_graph`](@ref) show it. The genes
are horizontal bars, and the two series are mirrored around them. The values are percentages of the base
neighborhoods.
"""
function put_changed_genes_configuration!(configuration::SeriesBarsGraphConfiguration)::Nothing
    configuration.values_orientation = HorizontalValues
    configuration.mirrored = true
    configuration.value_axis.title = "base neighborhoods"
    configuration.value_axis.scale.percent = true
    configuration.bar_axis.title = "gene"
    return nothing
end

"""
    add_changed_genes_default_annotations!(
        graph::SeriesBarsGraph;
        daf::DafReader,
        base_daf::DafReader,
    )::Nothing

Add the default annotations of the bars (the genes) of an [`improved_genes_graph`](@ref) or a
[`degraded_genes_graph`](@ref) of the `daf` and the `base_daf`: whether each gene is lateral, a regulator, and a marker
(see [`daf_fill_is_lateral!`](@ref MetacellsGraphs.DataSources.daf_fill_is_lateral!) and its siblings). The graph
measures the metacells against the base, so the annotations are of the `base_daf`. An annotation whose data the
`base_daf` doesn't have is left out.
"""
Base.@nospecializeinfer function add_changed_genes_default_annotations!(
    graph::SeriesBarsGraph;
    @nospecialize(daf::DafReader),  # NOLINT
    @nospecialize(base_daf::DafReader),
)::Nothing
    for (property, fill_property!) in (
        ("is_lateral", daf_fill_is_lateral!),
        ("is_regulator", daf_fill_is_regulator!),
        ("is_marker", daf_fill_is_marker!),
    )
        if has_vector(base_daf, "gene", property)
            fill_property!(annotations_colors_vector_fields(graph; index = add_annotation!(graph)), base_daf)
        end
    end
    return nothing
end

end  # module
