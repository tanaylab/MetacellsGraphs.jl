# Compile the uses of the data sources and the graphs which a notebook makes, when the package is precompiled, so that
# their first use in a session is fast. The uses are workload cases, which the compile test also runs, to check that a
# session compiles none of them.
module Workloads

using DataAxesFormats
using DataFrames
using PrecompileTools
using SomeGraphs
using SparseArrays

using ..DataSources
using ..HeatmapGraphs
using ..MetacellsGraphsSchema
using ..ScatterGraphs

import SomeGraphs.Images.graph_page_message

# A case of the workload: its `name`, the `variant` of the repository it reads (a key of
# `ARE_UMIS_SPARSE_PER_VARIANT`), and the `call` to make on that repository.
struct WorkloadCase
    name::String
    variant::String
    call::Function
end

# Each case calls the API through `Core.invokelatest`, since Python calls it dynamically. A small API function called
# directly is inlined into its caller. Then its own compiled code isn't cached, so a user's first call compiles it.

# The names of the entries of each axis of the workload's data. The workload uses them without reading them back, since
# what a `Daf` read returns has a type only known at run time.
const NAMES_PER_AXIS =
    Dict("gene" => ["A", "B", "C", "D", "E"], "metacell" => ["M1", "M2", "M3", "M4"], "block" => ["B1", "B2"])

# Whether the UMIs of each variant of the repository are sparse. A metacells repository may hold them either way.
const ARE_UMIS_SPARSE_PER_VARIANT = Dict("dense_UMIs" => false, "sparse_UMIs" => true)

# Write a small chain of two repositories into the `directory`, holding the properties the data sources read, with the
# same types as a metacells repository holds them. The `top` repository's base is the `base` repository next to it. The
# UMIs are sparse if `are_UMIs_sparse`.
function write_workload_daf(directory::AbstractString; are_UMIs_sparse::Bool = false)::Nothing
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
    Core.invokelatest(set_matrix!, base, "gene", "metacell", "UMIs", are_UMIs_sparse ? sparse(UMIs) : UMIs)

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
    block_UMIs = hcat(UMIs[:, 1] .+ UMIs[:, 2], UMIs[:, 3] .+ UMIs[:, 4])
    Core.invokelatest(set_matrix!, top, "gene", "block", "UMIs", are_UMIs_sparse ? sparse(block_UMIs) : block_UMIs)
    Core.invokelatest(set_matrix!, top, "block", "block", "is_in_neighborhood", [true false; false true])
    is_in_environment = sparse([true false; true false; false true; false true])
    Core.invokelatest(set_matrix!, top, "metacell", "block", "is_in_environment", is_in_environment)
    return nothing
end

# Write the `variant` of the workload's data into its own sub-directory of the `directory`.
function write_workload_variant(directory::AbstractString, variant::AbstractString)::Nothing
    write_workload_daf(joinpath(directory, variant); are_UMIs_sparse = ARE_UMIS_SPARSE_PER_VARIANT[variant])
    return nothing
end

# Open the `variant` of the workload's data, written into the `directory`, as a notebook opens it.
function open_workload_variant(directory::AbstractString, variant::AbstractString)::DafReader
    return Core.invokelatest(complete_daf, joinpath(directory, variant, "top"))::DafReader
end

# A fill of a graph: its name, and the call to make on the graph and the repository.
const GraphFill = Pair{String, Function}

# The cases of the graph named `graph_name`, on the `variant` of the repository. If `has_build_case`, the case
# `<graph_name>.build` calls `build` on the repository. The other cases are the `fill_cases` of the `fills`, and the
# `wire_case`.
function graph_cases(  # NOT COMPILED
    graph_name::AbstractString,
    variant::AbstractString,
    build::Function,
    fills::AbstractVector{GraphFill};
    has_build_case::Bool = true,
)::Vector{WorkloadCase}
    build_cases = has_build_case ? [WorkloadCase("$(graph_name).build", variant, build)] : WorkloadCase[]
    return [
        build_cases
        fill_cases(graph_name, variant, build, fills)
        wire_case(graph_name, variant, build, fills)
    ]
end

# The case `<graph_name>.wire` of the graph named `graph_name`, on the `variant` of the repository. It calls `build` on
# the repository, makes all the `fills`, and writes the page message of the graph (which is what showing a graph does).
function wire_case(  # NOT COMPILED
    graph_name::AbstractString,
    variant::AbstractString,
    build::Function,
    fills::AbstractVector{GraphFill},
)::WorkloadCase
    case_name = "$(graph_name).wire"
    return WorkloadCase(case_name, variant, daf -> filled_graph_wire(daf, build, fills))
end

# Build a graph from the `daf` repository, make all the `fills`, and write its page message.
Base.@nospecializeinfer function filled_graph_wire(
    @nospecialize(daf::DafReader),
    build::Function,
    fills::AbstractVector{GraphFill},
)::Nothing
    graph = build(daf)
    for (_, fill) in fills
        fill(graph, daf)
    end
    Core.invokelatest(graph_page_message, graph)
    return nothing
end

# The cases of the `fills` of the graph named `graph_name`, on the `variant` of the repository. Each of the `fills` is
# a case which calls `build` on the repository, and fills the graph.
function fill_cases(  # NOT COMPILED
    graph_name::AbstractString,
    variant::AbstractString,
    build::Function,
    fills::AbstractVector{GraphFill},
)::Vector{WorkloadCase}
    return WorkloadCase[
        WorkloadCase("$(graph_name).$(fill_name)", variant, daf -> fill(build(daf), daf)) for (fill_name, fill) in fills
    ]
end

# The suffix of the names of the cases of the `variant` of the repository. The cases of the dense UMIs have none.
function variant_suffix(variant::AbstractString)::String  # NOT COMPILED
    return ARE_UMIS_SPARSE_PER_VARIANT[variant] ? ".$(variant)" : ""
end

# A gene-gene graph of the entries of the `axis` of the `daf` repository.
Base.@nospecializeinfer function gene_gene(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
)::PointsGraph
    return Core.invokelatest(daf_gene_gene_graph, daf; axis, x_gene = "A", y_gene = "B")::PointsGraph
end

# A mask of the entries of the `axis` which selects only the entry at the `position`.
function entry_mask(axis::AbstractString, position::Integer)::Vector{Bool}  # NOT COMPILED
    return Bool[index == position for index in eachindex(NAMES_PER_AXIS[axis])]
end

# The differential expression report between the first two entries of the `axis` of the `daf` repository, given by
# their names.
Base.@nospecializeinfer function named_differential_expression_report(
    @nospecialize(daf::DafReader),
    axis::AbstractString,
)::DataFrame
    entries = NAMES_PER_AXIS[axis]
    return Core.invokelatest(
        daf_get_differential_expression_report,
        daf;
        axis,
        x_entries = entries[1:1],
        y_entries = entries[2:2],
    )::DataFrame
end

# The differential expression report of the UMIs of the named report of the entries of the `axis`.
Base.@nospecializeinfer function differential_expression_report_of_UMIs(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
)::DataFrame
    # `named_differential_expression_report` looks up the entries of the `axis`, so it specializes on it.
    report = Core.invokelatest(named_differential_expression_report, daf, axis)::DataFrame  # NOFLOSS
    return Core.invokelatest(
        get_differential_expression_report_of_UMIs;
        gene_names = report[!, "gene"],
        x_UMIs_per_gene = report[!, "x_UMIs"],
        y_UMIs_per_gene = report[!, "y_UMIs"],
        x_total_UMIs = UInt64(1000),
        y_total_UMIs = UInt64(1000),
        is_lateral_per_gene = report[!, "is_lateral"],
        is_marker_per_gene = trues(size(report, 1)),
    )::DataFrame
end

# The fill of a pooled fraction of the first (`position` 1) or second (2) entry of the `axis`, on the X or Y axis of a
# graph whose points are the genes of the differential expression report.
function pooled_fraction_fill(axis::AbstractString, position::Integer)::GraphFill  # NOT COMPILED
    fields = position == 1 ? x_axis_vector_fields : y_axis_vector_fields
    return "pooled_fraction_$(position)" =>
        (points, daf) -> Core.invokelatest(
            daf_fill_pooled_fraction!,
            Core.invokelatest(fields, points),
            daf;
            pooled_axis = axis,
            pooled_entries = NAMES_PER_AXIS[axis][position:position],
            entries = named_differential_expression_report(daf, axis)[!, "gene"],
        )
end

# The fills a notebook makes on a graph of the genes of the differential expression report between the first two
# entries of the `axis`.
function differential_expression_points_fills(axis::AbstractString)::Vector{GraphFill}  # NOT COMPILED
    return GraphFill[
        pooled_fraction_fill(axis, 1),
        pooled_fraction_fill(axis, 2),
        "values" => (points, daf) -> Core.invokelatest(
            put_differential_expression_values!,
            points,
            named_differential_expression_report(daf, axis),
        ),
        "configuration" => (points, _) -> Core.invokelatest(
            put_differential_expression_configuration!,
            points.configuration,
        ),
    ]
end

# The fills a notebook makes on a genes heatmap of the `axis`.
function genes_heatmap_fills(axis::AbstractString)::Vector{GraphFill}  # NOT COMPILED
    return GraphFill[
        "default_rows_annotations" => (heatmap, daf) -> Core.invokelatest(
            add_genes_heatmap_default_rows_annotations!,
            heatmap,
            daf,
        ),
        "default_columns_annotations" => (heatmap, daf) -> Core.invokelatest(
            add_genes_heatmap_default_columns_annotations!,
            heatmap,
            daf;
            axis,
        ),
        "is_marker_annotation" => (heatmap, daf) -> Core.invokelatest(
            daf_fill_is_marker!,
            Core.invokelatest(
                rows_annotations_colors_vector_fields,
                heatmap;
                index = Core.invokelatest(add_rows_annotation!, heatmap),
            ),
            daf,
        ),
        "n_cells_annotation" => (heatmap, daf) -> Core.invokelatest(
            daf_fill_n_cells!,
            Core.invokelatest(
                columns_annotations_colors_vector_fields,
                heatmap;
                index = Core.invokelatest(add_columns_annotation!, heatmap),
            ),
            daf;
            axis,
        ),
        "global_flow_order" => (heatmap, daf) -> Core.invokelatest(
            daf_fill_global_flow_order!,
            Core.invokelatest(columns_order_by_vector_data_fields, heatmap),
            daf;
            axis,
        ),
    ]
end

# The cases which read the UMIs, on the `variant` of the repository, for the entries of the `axis`.
function UMIs_cases(axis::AbstractString, variant::AbstractString)::Vector{WorkloadCase}  # NOT COMPILED
    suffix = variant_suffix(variant)
    x_entries = entry_mask(axis, 1)
    y_entries = entry_mask(axis, 2)
    return vcat(
        [
            WorkloadCase(
                "differential_expression_report.$(axis).masks$(suffix)",
                variant,
                daf -> Core.invokelatest(
                    daf_get_differential_expression_report,
                    daf;
                    axis,
                    x_entries,
                    y_entries,
                    genes = Core.invokelatest(daf_get_is_pertinent_marker_vector, daf),
                ),
            ),
            WorkloadCase(
                "differential_expression_report.$(axis).names$(suffix)",
                variant,
                daf -> named_differential_expression_report(daf, axis),
            ),
        ],
        graph_cases(
            "differential_expression.$(axis)$(suffix)",
            variant,
            differential_expression_build(axis),
            [pooled_UMIs_fill(axis)],
        ),
    )
end

# The build of a differential expression graph of the pertinent marker genes, between the first two entries of the
# `axis`.
function differential_expression_build(axis::AbstractString)::Function  # NOT COMPILED
    x_entries = entry_mask(axis, 1)
    y_entries = entry_mask(axis, 2)
    return daf -> Core.invokelatest(
        daf_differential_expression_graph,
        daf;
        axis,
        x_entries,
        y_entries,
        x_title = "T1",
        y_title = "T2",
        genes = Core.invokelatest(daf_get_is_pertinent_marker_vector, daf),
    )::PointsGraph
end

# The fill of the sizes of the points of a graph of the genes by their UMIs, pooled over the first two entries of the
# `axis`.
function pooled_UMIs_fill(axis::AbstractString)::GraphFill  # NOT COMPILED
    pooled_entries = entry_mask(axis, 1) .| entry_mask(axis, 2)
    return "pooled_UMIs" =>
        (points, daf) -> Core.invokelatest(
            daf_fill_pooled_UMIs!,
            Core.invokelatest(points_sizes_vector_fields, points),
            daf;
            pooled_axis = axis,
            pooled_entries,
        )
end

# The cases of the entries of the `axis`. The cases which read the UMIs run on the dense UMIs, and then on the sparse
# ones.
function axis_cases(axis::AbstractString)::Vector{WorkloadCase}  # NOT COMPILED
    top_markers_build =
        daf -> Core.invokelatest(
            daf_genes_heatmap_graph,
            daf;
            axis,
            genes = Core.invokelatest(daf_get_top_marker_gene_indices, daf; markers_count = 3),
            entries = trues(length(NAMES_PER_AXIS[axis])),
        )::HeatmapGraph
    return vcat(
        graph_cases(
            "gene_gene.$(axis)",
            "dense_UMIs",
            daf -> gene_gene(daf, axis),
            GraphFill[
                "default_colors" => (points, daf) -> Core.invokelatest(
                    add_gene_gene_default_colors!,
                    points,
                    daf;
                    axis,
                ),
                "default_sizes" => (points, daf) -> Core.invokelatest(add_gene_gene_default_sizes!, points, daf; axis),
                "n_cells" => (points, daf) -> Core.invokelatest(
                    daf_fill_n_cells!,
                    Core.invokelatest(points_sizes_vector_fields, points),
                    daf;
                    axis,
                ),
                "total_UMIs" => (points, daf) -> Core.invokelatest(
                    daf_fill_total_UMIs!,
                    Core.invokelatest(points_entities, points),
                    daf;
                    axis,
                ),
                "mean_total_UMIs_per_cell" => (points, daf) -> Core.invokelatest(
                    daf_fill_mean_total_UMIs_per_cell!,
                    Core.invokelatest(points_entities, points),
                    daf;
                    axis,
                ),
                "gene_expression" => (points, daf) -> Core.invokelatest(
                    daf_fill_gene_expression!,
                    Core.invokelatest(points_entities, points),
                    daf;
                    axis,
                    gene = "C",
                ),
                "global_flow_order" => (points, daf) -> Core.invokelatest(
                    daf_fill_global_flow_order!,
                    Core.invokelatest(points_entities, points),
                    daf;
                    axis,
                ),
            ],
        ),
        [
            WorkloadCase(
                "axis_entries_vector.$(axis)",
                "dense_UMIs",
                daf -> Core.invokelatest(daf_get_axis_entries_vector, daf; axis),
            ),
            WorkloadCase(
                "differential_expression_report_of_UMIs.$(axis)",
                "dense_UMIs",
                daf -> differential_expression_report_of_UMIs(daf, axis),
            ),
        ],
        # The graph is SomeGraphs.jl's empty points graph, whose build compiles nothing of its own, so it is no case of
        # its own.
        graph_cases(
            "differential_expression_points.$(axis)",
            "dense_UMIs",
            _ -> Core.invokelatest(points_graph)::PointsGraph,
            differential_expression_points_fills(axis);
            has_build_case = false,
        ),
        # A notebook combines these masks in Python, and passes the result.
        [
            WorkloadCase(
                "is_in_neighborhood_vector.$(axis)",
                "dense_UMIs",
                daf -> Core.invokelatest(daf_get_is_in_neighborhood_vector, daf; axis, block = "B1"),
            ),
            WorkloadCase(
                "is_in_categories_vector.$(axis)",
                "dense_UMIs",
                daf -> Core.invokelatest(
                    daf_get_is_in_categories_vector,
                    daf;
                    axis,
                    property = "type",
                    categories = ["T2"],
                ),
            ),
        ],
        graph_cases(
            "genes_heatmap.$(axis)",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_genes_heatmap_graph, daf; axis)::HeatmapGraph,
            genes_heatmap_fills(axis),
        ),
        # Its fills are given the same types as those of the genes heatmap above, so they are no cases of their own.
        [
            WorkloadCase("genes_heatmap.$(axis).top_markers.build", "dense_UMIs", top_markers_build),
            wire_case("genes_heatmap.$(axis).top_markers", "dense_UMIs", top_markers_build, genes_heatmap_fills(axis)),
        ],
        UMIs_cases(axis, "dense_UMIs"),
        UMIs_cases(axis, "sparse_UMIs"),
    )
end

# The cases the workload covers, in the order they run. To cover a new case (e.g. one a user's compile report shows),
# add it here.
const WORKLOAD_CASES = vcat(
    [
        WorkloadCase("is_marker_vector", "dense_UMIs", daf -> Core.invokelatest(daf_get_is_marker_vector, daf)),
        WorkloadCase(
            "is_pertinent_marker_vector",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_is_pertinent_marker_vector, daf),
        ),
        WorkloadCase(
            "top_marker_gene_indices",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_top_marker_gene_indices, daf; markers_count = 3),
        ),
        WorkloadCase(
            "skeleton_gene_indices",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_skeleton_gene_indices, daf),
        ),
        WorkloadCase(
            "top_marker_gene_names",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_top_marker_gene_names, daf; markers_count = 3),
        ),
        WorkloadCase("skeleton_gene_names", "dense_UMIs", daf -> Core.invokelatest(daf_get_skeleton_gene_names, daf)),
        WorkloadCase(
            "is_significant_gene_vector",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_is_significant_gene_vector, daf),
        ),
        WorkloadCase("type_axes", "dense_UMIs", daf -> Core.invokelatest(daf_get_type_axes, daf; axis = "metacell")),
        WorkloadCase(
            "type_group_axes",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_type_group_axes, daf; type_axis = "type"),
        ),
        WorkloadCase(
            "is_in_environment_vector",
            "dense_UMIs",
            daf -> Core.invokelatest(daf_get_is_in_environment_vector, daf; axis = "metacell", block = "B1"),
        ),
        WorkloadCase(
            "differential_expression_default_sizes",
            "dense_UMIs",
            _ -> Core.invokelatest(add_differential_expression_default_sizes!, Core.invokelatest(points_graph)),
        ),
        WorkloadCase(
            "fixed_size_configuration",
            "dense_UMIs",
            _ -> Core.invokelatest(
                put_fixed_size_configuration!,
                Core.invokelatest(points_sizes_vector_fields, Core.invokelatest(points_graph)::PointsGraph);
                size = 8,
            ),
        ),
    ],
    axis_cases("metacell"),
    # The other cases of the blocks call the same code as those of the metacells. Pooling the UMIs of blocks doesn't.
    # Neither does the page message of the graph of the genes of the differential expression report between blocks.
    [
        wire_case(
            "differential_expression_points.block",
            "dense_UMIs",
            _ -> Core.invokelatest(points_graph)::PointsGraph,
            differential_expression_points_fills("block"),
        ),
    ],
    fill_cases(
        "differential_expression.block",
        "dense_UMIs",
        differential_expression_build("block"),
        [pooled_UMIs_fill("block")],
    ),
    fill_cases(
        "differential_expression.block.sparse_UMIs",
        "sparse_UMIs",
        differential_expression_build("block"),
        [pooled_UMIs_fill("block")],
    ),
    # The gene-gene graphs below are built as those of `axis_cases`, so their builds are no cases of their own.
    graph_cases(
        "gene_gene.metacell.categories",
        "dense_UMIs",
        daf -> gene_gene(daf, "metacell"),
        GraphFill[
            "block" => (points, daf) -> Core.invokelatest(
                daf_fill_block!,
                Core.invokelatest(points_colors_vector_fields, points),
                daf;
                axis = "metacell",
            ),
            "type" => (points, daf) -> Core.invokelatest(
                daf_fill_category!,
                Core.invokelatest(points_colors_vector_fields, points),
                daf;
                axis = "metacell",
                property = "type",
            ),
            "is_doublet" => (points, daf) -> Core.invokelatest(
                daf_fill_boolean!,
                Core.invokelatest(points_entities, points),
                daf;
                axis = "metacell",
                property = "is_doublet",
            ),
            "umap_x" => (points, daf) -> Core.invokelatest(
                daf_fill_umap!,
                Core.invokelatest(points_entities, points),
                daf;
                axis = "metacell",
                coordinate = "x",
            ),
        ];
        has_build_case = false,
    ),
    graph_cases(
        "gene_gene.metacell.focused_type",
        "dense_UMIs",
        daf -> gene_gene(daf, "metacell"),
        GraphFill["focused_type" => (points, daf) -> Core.invokelatest(
            daf_fill_focused_type!,
            Core.invokelatest(points_colors_vector_fields, points),
            daf;
            axis = "metacell",
            type_axis = "type",
            group_axis = "system",
            group = "S1",
        ),];
        has_build_case = false,
    ),
    graph_cases(
        "gene_gene.block.metacells",
        "dense_UMIs",
        daf -> gene_gene(daf, "block"),
        GraphFill[
            "n_metacells" => (points, daf) -> Core.invokelatest(
                daf_fill_n_metacells!,
                Core.invokelatest(points_sizes_vector_fields, points),
                daf;
                axis = "block",
            ),
            "mean_cells_per_metacell" => (points, daf) -> Core.invokelatest(
                daf_fill_mean_cells_per_metacell!,
                Core.invokelatest(points_entities, points),
                daf;
                axis = "block",
            ),
            "mean_total_UMIs_per_metacell" => (points, daf) -> Core.invokelatest(
                daf_fill_mean_total_UMIs_per_metacell!,
                Core.invokelatest(points_entities, points),
                daf;
                axis = "block",
            ),
        ];
        has_build_case = false,
    ),
)

# Run every workload case, each on its variant of the repository, which is written and opened when its first case runs.
# This runs when the package is precompiled.
function run_workload()::Nothing
    mktempdir() do directory
        daf_per_variant = Dict{String, DafReader}()
        for workload_case in WORKLOAD_CASES
            daf = get(daf_per_variant, workload_case.variant, nothing)
            if daf === nothing
                write_workload_variant(directory, workload_case.variant)
                daf = open_workload_variant(directory, workload_case.variant)
                daf_per_variant[workload_case.variant] = daf
            end
            workload_case.call(daf)
        end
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
