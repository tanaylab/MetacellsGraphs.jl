nested_test("heatmap_graphs") do
    daf = MemoryDaf(; name = "test!")

    add_axis!(daf, "gene", ["A", "B", "C", "D", "E"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3", "M4"])
    add_axis!(daf, "block", ["B1", "B2"])

    set_vector!(daf, "metacell", "block", ["B1", "B1", "B2", "B2"])

    # The best marker is `A`, and `E` is no marker at all, so it is ranked above any count that can be asked for.
    set_vector!(daf, "gene", "marker_rank", UInt32[1, 2, 3, 4, typemax(UInt32)])
    set_vector!(daf, "gene", "is_skeleton", [true, true, false, false, false])

    set_matrix!(
        daf,
        "gene",
        "metacell",
        "log_linear_fraction",
        Float32[
            1.0 2.0 2.0 3.0
            3.0 2.0 2.0 1.0
            1.0 1.0 2.0 2.0
            2.0 2.0 2.0 2.0
            0.0 0.0 0.0 0.0
        ],
    )
    set_matrix!(
        daf,
        "gene",
        "block",
        "log_linear_fraction",
        Float32[
            1.5 2.5
            2.5 1.5
            1.0 2.0
            2.0 2.0
            0.0 0.0
        ],
    )

    # The layout takes the sizes it is given, so it serves a heatmap filled from any source.
    nested_test("configuration") do
        graph = heatmap_graph()
        put_genes_heatmap_configuration!(graph.configuration; n_genes = 3, n_entries = 1, columns_axis_title = "block")
        @test graph.configuration.origin == HeatmapTopLeft
        @test graph.configuration.rows.title == "gene"
        @test graph.configuration.columns.title == "block"
        @test graph.configuration.rows.tree_source == ClusteredTree
        @test graph.configuration.columns.tree_source === nothing
        @test graph.configuration.rows.order_source === nothing
        @test !graph.configuration.columns.show_ticks
        return nothing
    end

    nested_test("genes") do
        nested_test("markers") do
            genes = daf_get_top_marker_gene_indices(daf; markers_count = 100)
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes, rows_axis_title = "Marker genes")
            @test graph.data.rows.entities.names == ["A", "B", "C", "D"]
            @test graph.data.columns.entities.names == ["M1", "M2", "M3", "M4"]
            @test graph.data.entries.matrix[1, :] == Float32[0.5, 1.0, 1.0, 2.0]
            @test graph.configuration.rows.title == "Marker genes"
            @test graph.configuration.columns.title == "metacell"
            @test graph.configuration.rows.tree_source == ClusteredTree
            @test graph.configuration.columns.tree_source == ClusteredTree
            @test graph.configuration.entries.colors.scale.minimum == 0.125
            @test graph.configuration.entries.colors.scale.maximum == 8
            @test graph.configuration.entries.colors.palette.name == "BuWtRd"

            # There are too many columns to label, so they are named in the hovers only.
            @test !graph.configuration.columns.show_ticks
            @test graph.configuration.rows.show_ticks

            # The graph groups nothing and annotates nothing; the caller does.
            @test isempty(graph.data.columns.annotations)
            @test graph.data.columns.arrangement.groups.vector === nothing
            @test graph.data.columns.arrangement.subgroups.vector === nothing
            return nothing
        end

        # By default, the genes are the strongest markers, so `E`, which is no marker, is left out.
        nested_test("default") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing)
            @test graph.data.rows.entities.names == ["A", "B", "C", "D"]
            @test graph.data.rows.entities.mask === nothing
            @test graph.data.figure_title === nothing

            # The old name of the builder still builds it.
            old_graph = genes_heatmap_graph(daf; significant_fold = nothing)
            @test old_graph.data.rows.entities.names == ["A", "B", "C", "D"]
            return nothing
        end

        # The folds of `A` and `B` reach 1, those of `C` only 0.5, and those of `D` are 0. So at the default significant
        # fold of 1, `C` and `D` are hidden, and at 1.5, no gene is significant.
        nested_test("significant") do
            graph = daf_genes_heatmap_graph(daf)
            @test graph.data.rows.entities.names == ["A", "B", "C", "D"]
            @test graph.data.rows.entities.mask == [true, true, false, false]

            # Building the graph again gives the same arrays.
            other_graph = daf_genes_heatmap_graph(daf)
            @test other_graph.data.rows.entities.names === graph.data.rows.entities.names
            @test other_graph.data.rows.entities.mask === graph.data.rows.entities.mask
            @test other_graph.data.entries.matrix === graph.data.entries.matrix

            @test_throws "no gene has a fold of at least the significant_fold: 1.5" daf_genes_heatmap_graph(
                daf;
                significant_fold = 1.5,
            )
            return nothing
        end

        # The same mask, as a get. By default it covers all the genes, and `E`, whose folds are 0, has none.
        nested_test("is_significant_gene_vector") do
            @test daf_get_is_significant_gene_vector(daf) == [true, true, false, false, false]
            @test daf_get_is_significant_gene_vector(daf; genes = ["B", "C"]) == [true, false]
            @test daf_get_is_significant_gene_vector(daf; axis = "block", significant_fold = 0.5) ==
                  [true, true, true, false, false]
            @test daf_get_is_significant_gene_vector(daf) === daf_get_is_significant_gene_vector(daf)
            @test_throws "no gene has a fold of at least the significant_fold: 1.5" daf_get_is_significant_gene_vector(
                daf;
                significant_fold = 1.5,
            )
            @test_throws "negative significant_fold: -1" daf_get_is_significant_gene_vector(
                daf;
                significant_fold = -1,
                minimal_fold = -2,
            )
            return nothing
        end

        nested_test("markers_count") do
            genes = daf_get_top_marker_gene_indices(daf; markers_count = 2)
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            @test graph.data.rows.entities.names == ["A", "B"]
            @test graph.configuration.rows.title == "gene"
            return nothing
        end

        nested_test("skeletons") do
            genes = daf_get_skeleton_gene_indices(daf)
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes, figure_title = "skeleton genes")
            @test graph.data.rows.entities.names == ["A", "B"]
            @test graph.data.entries.matrix[2, :] == Float32[2.0, 1.0, 1.0, 0.5]

            # The title says which genes are shown, and the axis says what a row is.
            @test graph.data.figure_title == "skeleton genes"
            @test graph.configuration.rows.title == "gene"
            return nothing
        end

        nested_test("blocks") do
            genes = daf_get_top_marker_gene_indices(daf; markers_count = 100)
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, axis = "block", genes)
            @test graph.data.rows.entities.names == ["A", "B", "C", "D"]
            @test graph.data.columns.entities.names == ["B1", "B2"]
            @test graph.data.entries.matrix[1, :] == 2 .^ Float32[-0.5, 0.5]
            @test graph.configuration.columns.title == "block"
            return nothing
        end

        # A single gene has nothing to be ordered against, so there is nothing to cluster.
        nested_test("one") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes = ["A"])
            @test graph.data.rows.entities.names == ["A"]
            @test graph.configuration.rows.tree_source === nothing
            @test graph.configuration.columns.tree_source == ClusteredTree
            return nothing
        end
    end

    # Grouping and annotating the columns is a second call, so any per-entry property can do either.
    nested_test("columns") do
        add_axis!(daf, "type", ["X", "Y"])
        set_vector!(daf, "type", "color", ["red", "blue"])
        set_vector!(daf, "metacell", "type", ["X", "X", "Y", "Y"])

        # The flow order runs the types in the reverse of the order the type axis holds them in.
        set_vector!(daf, "type", "global_flow_order", UInt32[2, 1])

        genes = daf_get_skeleton_gene_indices(daf)

        nested_test("annotation") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            index = add_columns_annotation!(graph)
            daf_fill_type!(columns_annotations_colors_vector_fields(graph; index), daf; show_legend = false)
            @test graph.data.columns.annotations[1].values.vector == ["X", "X", "Y", "Y"]
            @test graph.data.columns.annotations[1].values.title == "type"
            @test Dict(palette_pairs(graph.data.columns.annotations[1].colors.palette)) ==
                  Dict("X" => "red", "Y" => "blue", "" => EMPTY_CATEGORY_COLOR)
            @test !graph.data.columns.annotations[1].colors.legend.show
            @test hover_lines_texts(graph.data.columns.entities.hover_lines) ==
                  ["type: X", "type: X", "type: Y", "type: Y"]
            return nothing
        end

        # The default annotations are those the data has: the types of the metacells, but the genes have no lateral flag
        # until it is set, and the blocks have no types.
        nested_test("default_annotations") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            add_genes_heatmap_default_rows_annotations!(graph, daf)
            add_genes_heatmap_default_columns_annotations!(graph, daf)
            @test isempty(graph.data.rows.annotations)
            @test graph.data.columns.annotations[1].values.vector == ["X", "X", "Y", "Y"]

            set_vector!(daf, "gene", "is_lateral", [false, true, false, false, false])
            add_genes_heatmap_default_rows_annotations!(graph, daf)
            @test graph.data.rows.annotations[1].values.vector == ["false", "true"]

            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, axis = "block", genes)
            add_genes_heatmap_default_columns_annotations!(graph, daf; axis = "block")
            @test isempty(graph.data.columns.annotations)

            # A `type` which isn't a type axis isn't a default.
            set_scalar!(daf, "type_is_type", false)
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            add_genes_heatmap_default_columns_annotations!(graph, daf)
            @test isempty(graph.data.columns.annotations)
            return nothing
        end

        nested_test("group_by_type") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            daf_fill_type!(columns_groups_vector_data_fields(graph), daf)
            @test graph.data.columns.arrangement.groups.vector == ["X", "X", "Y", "Y"]
            return nothing
        end

        nested_test("group_by_block") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            daf_fill_block!(columns_groups_vector_data_fields(graph), daf)
            @test graph.data.columns.arrangement.groups.vector == ["B1", "B1", "B2", "B2"]
            @test hover_lines_texts(graph.data.columns.entities.hover_lines) ==
                  ["block: B1", "block: B1", "block: B2", "block: B2"]
            return nothing
        end

        # Naming both levels nests them: the blocks are grouped inside the types.
        nested_test("group_by_both") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            daf_fill_global_flow_order!(columns_groups_vector_data_fields(graph), daf)
            daf_fill_block!(columns_subgroups_vector_data_fields(graph), daf)
            @test graph.data.columns.arrangement.groups.vector == UInt32[2, 2, 1, 1]
            @test graph.data.columns.arrangement.subgroups.vector == ["B1", "B1", "B2", "B2"]
            return nothing
        end

        # Ordering is apart from grouping: each block stays together, and the blocks follow the flow order of their
        # types, which puts `B2` (of type `Y`) first.
        nested_test("group_by_block_order_by_flow") do
            graph = daf_genes_heatmap_graph(daf; significant_fold = nothing, genes)
            daf_fill_block!(columns_groups_vector_data_fields(graph), daf)
            daf_fill_global_flow_order!(columns_order_by_vector_data_fields(graph), daf)
            @test graph.data.columns.arrangement.order_by.vector == UInt32[2, 2, 1, 1]
            columns_order = side_placement(columns_side(graph)).order
            @test sort(columns_order[1:2]) == [3, 4]
            @test sort(columns_order[3:4]) == [1, 2]
            return nothing
        end
    end
end
