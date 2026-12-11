# Compile the uses of the data sources and the graphs which a notebook makes, when the package is precompiled, so that
# their first use in a session is fast.
module Workloads

using DataAxesFormats
using DataFrames
using PrecompileTools
using SomeGraphs
using SparseArrays

using ..DataSources
using ..HeatmapGraphs
using ..ScatterGraphs

import SomeGraphs.Common.graph_to_json

# The names of the entries of each axis of the workload's data. The workload uses them without reading them back, since
# what a `Daf` read returns has a type only known at run time.
const NAMES_PER_AXIS =
    Dict("gene" => ["A", "B", "C", "D", "E"], "metacell" => ["M1", "M2", "M3", "M4"], "block" => ["B1", "B2"])

# Write a small chain of two repositories into the `directory`, holding the properties the data sources read, with the
# same types as a metacells repository holds them. The `top` repository's base is the `base` repository next to it.
function write_workload_daf(directory::AbstractString)::Nothing
    genes = NAMES_PER_AXIS["gene"]
    metacells = NAMES_PER_AXIS["metacell"]

    base = Core.invokelatest(FilesDaf, joinpath(directory, "base"), "w"; name = "base")::FilesDaf
    Core.invokelatest(add_axis!, base, "gene", genes)
    Core.invokelatest(add_axis!, base, "metacell", metacells)
    Core.invokelatest(add_axis!, base, "type", ["T1", "T2"])
    Core.invokelatest(set_vector!, base, "type", "color", ["red", "blue"])
    Core.invokelatest(set_vector!, base, "type", "global_flow_order", UInt32[2, 1])
    Core.invokelatest(add_axis!, base, "system", ["S1", "S2"])
    Core.invokelatest(set_vector!, base, "system", "color", ["green", "purple"])
    Core.invokelatest(set_vector!, base, "type", "system", ["S1", "S2"])
    Core.invokelatest(set_scalar!, base, "system_is_type_group", true)
    Core.invokelatest(set_vector!, base, "gene", "is_lateral", sparsevec([2], [true], 5))
    Core.invokelatest(set_vector!, base, "gene", "is_marker", [true, true, true, false, false])
    Core.invokelatest(set_vector!, base, "gene", "marker_rank", UInt32[1, 2, 3, typemax(UInt32), typemax(UInt32)])
    Core.invokelatest(set_vector!, base, "gene", "is_skeleton", [true, true, false, false, false])
    Core.invokelatest(set_vector!, base, "metacell", "type", ["T1", "T1", "T2", "T2"])
    Core.invokelatest(set_vector!, base, "metacell", "n_cells", UInt32[10, 20, 30, 40])
    Core.invokelatest(set_vector!, base, "metacell", "total_UMIs", UInt32[100, 200, 300, 400])
    Core.invokelatest(set_vector!, base, "metacell", "is_doublet", [false, true, false, false])
    Core.invokelatest(set_vector!, base, "metacell", "umap_x", Float32[0, 1, 2, 3])
    Core.invokelatest(set_vector!, base, "metacell", "umap_y", Float32[3, 2, 1, 0])
    # The third gene differs by far more than the significant fold between the blocks, so the genes heatmap of either
    # axis has a significant gene.
    fractions = Float32[
        0.1 0.2 0.3 0.4
        0.4 0.3 0.2 0.1
        0.0 0.0 0.1 0.1
        0.2 0.2 0.2 0.2
        0.1 0.1 0.1 0.1
    ]
    Core.invokelatest(set_matrix!, base, "gene", "metacell", "linear_fraction", fractions)
    Core.invokelatest(set_matrix!, base, "gene", "metacell", "log_linear_fraction", log2.(fractions .+ Float32(1e-5)))
    UMIs = round.(UInt32, fractions .* [100 200 300 400])
    Core.invokelatest(set_matrix!, base, "gene", "metacell", "UMIs", UMIs)

    top = Core.invokelatest(FilesDaf, joinpath(directory, "top"), "w"; name = "top")::FilesDaf
    Core.invokelatest(add_axis!, top, "gene", genes)
    Core.invokelatest(add_axis!, top, "metacell", metacells)
    Core.invokelatest(add_axis!, top, "block", NAMES_PER_AXIS["block"])
    Core.invokelatest(set_base_daf_links!, top, base)
    Core.invokelatest(set_vector!, top, "metacell", "block", ["B1", "B1", "B2", "B2"])
    Core.invokelatest(set_vector!, top, "block", "type", ["T1", "T2"])
    Core.invokelatest(set_vector!, top, "block", "n_metacells", UInt32[2, 2])
    Core.invokelatest(set_vector!, top, "block", "n_cells", UInt32[30, 70])
    Core.invokelatest(set_vector!, top, "block", "total_UMIs", UInt32[300, 700])
    Core.invokelatest(set_matrix!, top, "gene", "block", "linear_fraction", fractions[:, [1, 3]])
    Core.invokelatest(
        set_matrix!,
        top,
        "gene",
        "block",
        "log_linear_fraction",
        log2.(fractions[:, [1, 3]] .+ Float32(1e-5)),
    )
    Core.invokelatest(
        set_matrix!,
        top,
        "gene",
        "block",
        "UMIs",
        hcat(UMIs[:, 1] .+ UMIs[:, 2], UMIs[:, 3] .+ UMIs[:, 4]),
    )
    Core.invokelatest(set_matrix!, top, "block", "block", "is_in_neighborhood", [true false; false true])
    is_in_environment = sparse([true false; true false; false true; false true])
    Core.invokelatest(set_matrix!, top, "metacell", "block", "is_in_environment", is_in_environment)
    return nothing
end

# Make the graphs a notebook makes, from a chain of repositories opened as a notebook opens them, filling them by each
# data source a notebook offers, and convert each to JSON (which is what showing a graph does). This runs when the
# package is precompiled. Each function of a lab package (here and in `write_workload_daf`) is called through
# `Core.invokelatest`, as Python calls them dynamically: a function called directly is inlined, so its own compiled
# code isn't cached.
function run_workload()::Nothing
    mktempdir() do directory
        write_workload_daf(directory)
        daf = Core.invokelatest(complete_daf, joinpath(directory, "top"))::DafReader
        for axis in ("metacell", "block")
            points = Core.invokelatest(gene_gene_graph, daf; axis, x_gene = "A", y_gene = "B")::PointsGraph
            Core.invokelatest(add_gene_gene_default_colors!, points, daf; axis)
            Core.invokelatest(add_gene_gene_default_sizes!, points, daf; axis)
            Core.invokelatest(fill_n_cells!, Core.invokelatest(points_sizes_vector_fields, points), daf; axis)
            Core.invokelatest(fill_total_UMIs!, Core.invokelatest(points_entities, points), daf; axis)
            Core.invokelatest(fill_mean_total_UMIs_per_cell!, Core.invokelatest(points_entities, points), daf; axis)
            Core.invokelatest(fill_gene_expression!, Core.invokelatest(points_entities, points), daf; axis, gene = "C")
            Core.invokelatest(fill_global_flow_order!, Core.invokelatest(points_entities, points), daf; axis)
            Core.invokelatest(graph_to_json, points)

            Core.invokelatest(get_axis_entries_vector, daf; axis)
            entries = NAMES_PER_AXIS[axis]
            Core.invokelatest(get_is_marker_vector, daf)
            Core.invokelatest(
                get_differential_expression_report,
                daf;
                axis,
                x_entries = Bool[index == 1 for index in eachindex(entries)],
                y_entries = Bool[index == 2 for index in eachindex(entries)],
                genes = Core.invokelatest(get_is_pertinent_marker_vector, daf),
            )
            report = Core.invokelatest(
                get_differential_expression_report,
                daf;
                axis,
                x_entries = entries[1:1],
                y_entries = entries[2:2],
            )::DataFrame
            Core.invokelatest(
                get_differential_expression_report_of_UMIs;
                gene_names = report[!, "gene"],
                x_UMIs_per_gene = report[!, "x_UMIs"],
                y_UMIs_per_gene = report[!, "y_UMIs"],
                x_total_UMIs = UInt64(1000),
                y_total_UMIs = UInt64(1000),
                is_lateral_per_gene = report[!, "is_lateral"],
            )
            points = Core.invokelatest(points_graph)::PointsGraph
            for (sinks, pooled_entries) in (
                (Core.invokelatest(x_axis_vector_fields, points), entries[1:1]),
                (Core.invokelatest(y_axis_vector_fields, points), entries[2:2]),
            )
                Core.invokelatest(
                    fill_pooled_fraction!,
                    sinks,
                    daf;
                    pooled_axis = axis,
                    pooled_entries,
                    entries = report[!, "gene"],
                )
            end
            Core.invokelatest(put_differential_expression_values!, points, report)
            Core.invokelatest(put_differential_expression_configuration!, points.configuration)
            Core.invokelatest(graph_to_json, points)
            x_entries = Bool[index == 1 for index in eachindex(entries)]
            y_entries = Bool[index == 2 for index in eachindex(entries)]
            differential_expression = Core.invokelatest(
                differential_expression_graph,
                daf;
                axis,
                x_entries,
                y_entries,
                x_title = "T1",
                y_title = "T2",
                genes = Core.invokelatest(get_is_pertinent_marker_vector, daf),
            )::PointsGraph
            Core.invokelatest(
                fill_pooled_UMIs!,
                Core.invokelatest(points_sizes_vector_fields, differential_expression),
                daf;
                pooled_axis = axis,
                pooled_entries = x_entries .| y_entries,
            )
            Core.invokelatest(graph_to_json, differential_expression)
            Core.invokelatest(add_differential_expression_default_sizes!, Core.invokelatest(points_graph))
            Core.invokelatest(
                put_fixed_size_configuration!,
                Core.invokelatest(points_sizes_vector_fields, Core.invokelatest(points_graph)::PointsGraph);
                size = 8,
            )

            # A notebook combines these masks in Python, and passes the result.
            Core.invokelatest(get_is_in_neighborhood_vector, daf; axis, block = "B1")
            Core.invokelatest(get_is_in_categories_vector, daf; axis, property = "type", categories = ["T2"])
            for heatmap in (
                Core.invokelatest(genes_heatmap_graph, daf; axis)::HeatmapGraph,
                Core.invokelatest(
                    genes_heatmap_graph,
                    daf;
                    axis,
                    genes = Core.invokelatest(get_top_marker_gene_indices, daf; markers_count = 3),
                    entries = trues(length(NAMES_PER_AXIS[axis])),
                )::HeatmapGraph,
            )
                Core.invokelatest(add_genes_heatmap_default_rows_annotations!, heatmap, daf)
                Core.invokelatest(add_genes_heatmap_default_columns_annotations!, heatmap, daf; axis)
                annotation = Core.invokelatest(
                    rows_annotations_colors_vector_fields,
                    heatmap,
                    Core.invokelatest(add_rows_annotation!, heatmap),
                )
                Core.invokelatest(fill_is_marker!, annotation, daf)
                annotation = Core.invokelatest(
                    columns_annotations_colors_vector_fields,
                    heatmap,
                    Core.invokelatest(add_columns_annotation!, heatmap),
                )
                Core.invokelatest(fill_n_cells!, annotation, daf; axis)
                Core.invokelatest(
                    fill_global_flow_order!,
                    Core.invokelatest(columns_order_by_vector_data_fields, heatmap),
                    daf;
                    axis,
                )
                Core.invokelatest(graph_to_json, heatmap)
            end
        end

        points = Core.invokelatest(gene_gene_graph, daf; axis = "metacell", x_gene = "A", y_gene = "B")::PointsGraph
        Core.invokelatest(fill_block!, Core.invokelatest(points_colors_vector_fields, points), daf; axis = "metacell")
        Core.invokelatest(
            fill_category!,
            Core.invokelatest(points_colors_vector_fields, points),
            daf;
            axis = "metacell",
            property = "type",
        )
        Core.invokelatest(
            fill_boolean!,
            Core.invokelatest(points_entities, points),
            daf;
            axis = "metacell",
            property = "is_doublet",
        )
        Core.invokelatest(
            fill_umap!,
            Core.invokelatest(points_entities, points),
            daf;
            axis = "metacell",
            coordinate = "x",
        )
        Core.invokelatest(get_is_in_environment_vector, daf; axis = "metacell", block = "B1")
        Core.invokelatest(get_skeleton_gene_indices, daf)
        Core.invokelatest(get_type_axes, daf; axis = "metacell")
        Core.invokelatest(get_type_group_axes, daf; type_axis = "type")
        Core.invokelatest(graph_to_json, points)

        points = Core.invokelatest(gene_gene_graph, daf; axis = "metacell", x_gene = "A", y_gene = "B")::PointsGraph
        Core.invokelatest(
            fill_focused_type!,
            Core.invokelatest(points_colors_vector_fields, points),
            daf;
            axis = "metacell",
            type_axis = "type",
            group_axis = "system",
            group = "S1",
        )
        Core.invokelatest(graph_to_json, points)

        points = Core.invokelatest(gene_gene_graph, daf; axis = "block", x_gene = "A", y_gene = "B")::PointsGraph
        Core.invokelatest(fill_n_metacells!, Core.invokelatest(points_sizes_vector_fields, points), daf; axis = "block")
        Core.invokelatest(
            fill_mean_cells_per_metacell!,
            Core.invokelatest(points_entities, points),
            daf;
            axis = "block",
        )
        Core.invokelatest(
            fill_mean_total_UMIs_per_metacell!,
            Core.invokelatest(points_entities, points),
            daf;
            axis = "block",
        )
        Core.invokelatest(graph_to_json, points)
        return nothing
    end
    return nothing
end

# Debug logging of `Daf` makes progress meters, so its loops compile for them, and a user's session (without debug
# logging) compiles them again. So the workload always runs without it, whoever installs the package.
@compile_workload begin
    withenv(run_workload, "JULIA_DEBUG" => nothing)
end

end  # module
