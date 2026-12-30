nested_test("scatter_graphs") do
    daf = MemoryDaf(; name = "test!")

    add_axis!(daf, "gene", ["A", "B", "C"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3", "M4"])
    add_axis!(daf, "block", ["B1", "B2"])

    # A zero fraction is what the regularization exists for, so one of each is included.
    set_matrix!(
        daf,
        "gene",
        "metacell",
        "linear_fraction",
        Float32[
            0.1 0.2 0.3 0.4
            0.4 0.3 0.2 0.1
            0.0 0.1 0.0 0.1
        ],
    )
    set_matrix!(
        daf,
        "gene",
        "block",
        "linear_fraction",
        Float32[
            0.15 0.35
            0.35 0.15
            0.05 0.05
        ],
    )

    set_vector!(daf, "metacell", "umap_x", Float32[0.0, 1.0, 2.0, 3.0])
    set_vector!(daf, "metacell", "umap_y", Float32[3.0, 2.0, 1.0, 0.0])
    set_vector!(daf, "block", "umap_x", Float32[0.5, 2.5])
    set_vector!(daf, "block", "umap_y", Float32[2.5, 0.5])

    nested_test("gene_gene") do
        nested_test("metacells") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
            @test graph.data.x.vector == Float32[0.1, 0.2, 0.3, 0.4]
            @test graph.data.y.vector == Float32[0.4, 0.3, 0.2, 0.1]
            @test graph.data.x.title == "A percent"
            @test graph.data.y.title == "B percent"
            @test graph.configuration.x_axis.scale.log_base == Log10Base
            @test graph.configuration.y_axis.scale.log_regularization == 1.0f-5
            @test graph.configuration.x_axis.scale.percent
            @test graph.configuration.y_axis.scale.percent
            @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                  "A percent: 10.0% (<sub>10</sub>1.00)<br>B percent: 40.0% (<sub>10</sub>1.60)"

            # The graph says nothing about the colors of the points; the caller does.
            @test graph.data.points.colors.vector === nothing

            # The old name of the builder still builds it.
            old_graph = gene_gene_graph(daf; x_gene = "A", y_gene = "B")
            @test old_graph.data.x.vector == graph.data.x.vector
            return nothing
        end

        nested_test("blocks") do
            graph = daf_gene_gene_graph(daf; axis = "block", x_gene = "A", y_gene = "C")
            @test graph.data.x.vector == Float32[0.15, 0.35]
            @test graph.data.y.vector == Float32[0.05, 0.05]
            @test graph.data.points.entities.names == ["B1", "B2"]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[2] ==
                  "A percent: 35.0% (<sub>10</sub>1.54)<br>C percent: 5.00% (<sub>10</sub>0.70)"
            return nothing
        end

        nested_test("fraction") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", percent = false)
            @test graph.data.x.title == "A fraction"
            @test !graph.configuration.x_axis.scale.percent
            @test !graph.configuration.y_axis.scale.percent
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                  "A fraction: 0.100 (<sub>10</sub>-1.00)<br>B fraction: 0.400 (<sub>10</sub>-0.40)"
            compile_graph(graph)
            return nothing
        end

        nested_test("entries") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", entries = ["M1", "M3"])
            @test graph.data.x.vector == Float32[0.1, 0.3]
            @test graph.data.y.vector == Float32[0.4, 0.2]
            @test graph.data.points.entities.names == ["M1", "M3"]
            return nothing
        end

        # The title says which entries are shown, and the axes say what they measure.
        nested_test("figure_title") do
            graph =
                daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", entries = ["M1", "M3"], figure_title = "M1, M3")
            @test graph.data.figure_title == "M1, M3"
            @test graph.data.x.title == "A percent"
            return nothing
        end

        nested_test("regularization") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", gene_fraction_regularization = 1e-3)
            @test graph.configuration.x_axis.scale.log_regularization == 1.0f-3
            @test graph.configuration.y_axis.scale.log_regularization == 1.0f-3
            return nothing
        end

        nested_test("log_base") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", log_base = Log2Base)
            @test graph.configuration.x_axis.scale.log_base == Log2Base
            @test graph.configuration.y_axis.scale.log_base == Log2Base
            return nothing
        end

        nested_test("linear") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", log_base = nothing)
            @test graph.configuration.x_axis.scale.log_base === nothing
            @test graph.configuration.x_axis.scale.log_regularization == 0
            @test graph.configuration.y_axis.scale.log_base === nothing
            @test graph.configuration.y_axis.scale.log_regularization == 0
            compile_graph(graph)
            return nothing
        end

        nested_test("same_scale") do
            nested_test("()") do
                graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
                @test graph.configuration.same_scale
                return nothing
            end

            nested_test("false") do
                graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", same_scale = false)
                @test !graph.configuration.same_scale
                return nothing
            end
        end

        nested_test("maximum_fraction") do
            nested_test("()") do
                graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
                for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
                    @test scale.minimum == 0
                    @test scale.maximum == Float32(MAXIMUM_GENE_FRACTION_FOR_GRAPHS)
                end
                compile_graph(graph)
                return nothing
            end

            nested_test("value") do
                graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", maximum_fraction = 0.5)
                @test graph.configuration.x_axis.scale.maximum == 0.5
                @test graph.configuration.y_axis.scale.maximum == 0.5
                return nothing
            end

            nested_test("nothing") do
                graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B", maximum_fraction = nothing)
                for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
                    @test scale.minimum === nothing
                    @test scale.maximum === nothing
                end
                return nothing
            end
        end

        # The default colors and sizes are those the data has. The points are uncolored until the types are set, and
        # until the numbers of cells are set they get the fixed size of their axis. The blocks have no types.
        nested_test("defaults") do
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
            add_gene_gene_default_colors!(graph, daf)
            add_gene_gene_default_sizes!(graph, daf)
            @test graph.data.points.colors.vector === nothing
            @test graph.data.points.sizes.vector === nothing
            @test graph.configuration.points.sizes.fixed == METACELL_POINT_SIZE_FOR_GRAPHS

            graph = daf_gene_gene_graph(daf; axis = "block", x_gene = "A", y_gene = "B")
            add_gene_gene_default_sizes!(graph, daf; axis = "block")
            @test graph.configuration.points.sizes.fixed == BLOCK_POINT_SIZE_FOR_GRAPHS

            add_axis!(daf, "type", ["X", "Y"])
            set_vector!(daf, "metacell", "type", ["X", "X", "Y", "Y"])
            set_vector!(daf, "metacell", "n_cells", UInt32[10, 20, 30, 40])
            set_vector!(daf, "block", "n_cells", UInt32[30, 70])
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
            add_gene_gene_default_colors!(graph, daf)
            add_gene_gene_default_sizes!(graph, daf)
            @test graph.data.points.colors.vector == ["X", "X", "Y", "Y"]
            @test graph.data.points.sizes.vector == UInt32[10, 20, 30, 40]
            @test graph.configuration.points.sizes.fixed === nothing

            graph = daf_gene_gene_graph(daf; axis = "block", x_gene = "A", y_gene = "B")
            add_gene_gene_default_colors!(graph, daf; axis = "block")
            add_gene_gene_default_sizes!(graph, daf; axis = "block")
            @test graph.data.points.colors.vector === nothing
            @test graph.data.points.sizes.vector == UInt32[30, 70]

            # A `type` which isn't a type axis isn't a default.
            set_scalar!(daf, "type_is_type", false)
            graph = daf_gene_gene_graph(daf; x_gene = "A", y_gene = "B")
            add_gene_gene_default_colors!(graph, daf)
            @test graph.data.points.colors.vector === nothing
            return nothing
        end
    end

    nested_test("umap") do
        nested_test("metacells") do
            graph = daf_umap_graph(daf)
            @test graph.data.x.vector == Float32[0.0, 1.0, 2.0, 3.0]
            @test graph.data.y.vector == Float32[3.0, 2.0, 1.0, 0.0]
            @test graph.data.x.title == "umap_x"
            @test graph.data.y.title == "umap_y"
            @test !graph.configuration.x_axis.show_ticks
            @test !graph.configuration.y_axis.show_grid
            @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]
            @test graph.configuration.points_title == "metacell"

            # A UMAP coordinate is the arbitrary output of the projection, so it says nothing in a hover.
            @test isempty(graph.data.points.entities.hover_lines)

            # The old name of the builder still builds it.
            @test umap_graph(daf).data.x.vector == graph.data.x.vector
            return nothing
        end

        nested_test("blocks") do
            graph = daf_umap_graph(daf; axis = "block")
            @test graph.data.x.vector == Float32[0.5, 2.5]
            @test graph.data.y.vector == Float32[2.5, 0.5]
            @test graph.data.points.entities.names == ["B1", "B2"]
            return nothing
        end

        nested_test("figure_title") do
            graph = daf_umap_graph(daf; figure_title = "all metacells")
            @test graph.data.figure_title == "all metacells"
            return nothing
        end

        # The default sizes are the numbers of cells, or the fixed size of the axis without them.
        nested_test("defaults") do
            graph = daf_umap_graph(daf)
            add_umap_default_sizes!(graph, daf)
            @test graph.configuration.points.sizes.fixed == METACELL_POINT_SIZE_FOR_GRAPHS

            set_vector!(daf, "metacell", "n_cells", UInt32[10, 20, 30, 40])
            graph = daf_umap_graph(daf)
            add_umap_default_sizes!(graph, daf)
            @test graph.data.points.sizes.vector == UInt32[10, 20, 30, 40]

            # Genes have their own fixed size, and an axis without one is an error.
            graph = points_graph()
            add_umap_default_sizes!(graph, daf; axis = "gene")
            @test graph.configuration.points.sizes.fixed == GENE_POINT_SIZE_FOR_GRAPHS
            add_axis!(daf, "cell", ["C1", "C2"])
            @test_throws "no default point size for the axis: cell" add_umap_default_sizes!(
                points_graph(),
                daf;
                axis = "cell",
            )
            return nothing
        end
    end

    # Coloring the points is a second call, so any per-entry property can be the color.
    nested_test("colors") do
        add_axis!(daf, "type", ["X", "Y"])
        set_vector!(daf, "type", "color", ["red", "blue"])
        set_vector!(daf, "metacell", "type", ["X", "X", "Y", "Y"])

        nested_test("type") do
            graph = daf_umap_graph(daf)
            daf_fill_type!(points_colors_vector_fields(graph), daf)
            @test graph.data.points.colors.vector == ["X", "X", "Y", "Y"]
            @test graph.data.points.colors.title == "type"
            @test Dict(palette_pairs(graph.configuration.points.colors.palette)) ==
                  Dict("X" => "red", "Y" => "blue", "" => EMPTY_CATEGORY_COLOR)
            @test graph.configuration.points.colors.legend.show
            @test hover_lines_texts(graph.data.points.entities.hover_lines) ==
                  ["type: X", "type: X", "type: Y", "type: Y"]
            return nothing
        end

        nested_test("total_UMIs") do
            set_vector!(daf, "metacell", "total_UMIs", UInt32[100, 200, 300, 400])
            graph = daf_umap_graph(daf)
            daf_fill_total_UMIs!(points_colors_vector_fields(graph), daf)
            @test graph.data.points.colors.vector == UInt32[100, 200, 300, 400]
            @test graph.configuration.points.colors.scale.log_base == Log10Base
            return nothing
        end
    end

    nested_test("gene_base_delta_correlations") do
        # The base is the repository the blocks and the expression come from, and the other repository holds the same
        # genes correlated over the same base blocks. Gene `A` improves in `B1` and degrades in `B2`; gene `B` is
        # correlated in no base block at all, so it has nothing to show.
        add_axis!(daf, "base_block", ["B1", "B2"])
        set_matrix!(
            daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
            Float32[
                0.4 0.6
                0.0 0.0
                0.5 0.5
            ],
        )

        base_daf = MemoryDaf(; name = "base!")
        add_axis!(base_daf, "gene", ["A", "B", "C"])
        add_axis!(base_daf, "block", ["B1", "B2"])
        add_axis!(base_daf, "base_block", ["B1", "B2"])
        set_matrix!(
            base_daf,
            "gene",
            "block",
            "linear_fraction",
            Float32[
                0.15 0.35
                0.35 0.15
                0.05 0.05
            ],
        )
        set_matrix!(
            base_daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
            Float32[
                0.3 0.7
                0.0 0.0
                0.5 0.0
            ],
        )

        nested_test("()") do
            graph = sharpened_gene_base_delta_correlations_graph(; daf, base_daf, gene = "A")
            @test isapprox(graph.data.x.vector, Float32[0.1, -0.1])
            @test graph.data.y.vector == Float32[0.15, 0.35]
            @test graph.data.x.title == "correlation change"
            @test graph.data.y.title == "A percent"
            @test graph.configuration.y_axis.scale.log_base == Log10Base
            @test !graph.configuration.x_axis.scale.include_hidden
            @test !graph.configuration.y_axis.scale.include_hidden
            configuration = PointsGraphConfiguration()
            put_hidden_entries_configuration!(configuration)
            @test !configuration.x_axis.scale.include_hidden
            @test !configuration.y_axis.scale.include_hidden
            @test graph.data.points.entities.names == ["B1", "B2"]
            @test graph.data.points.entities.mask == [true, true]
            @test graph.data.points.colors.vector === nothing
            return nothing
        end

        # A gene correlated in only some of the base blocks is shown in those, since a zero base correlation is the
        # gene saying nothing about the block rather than a correlation of zero. The rest are hidden, not dropped.
        nested_test("uncorrelated") do
            graph = sharpened_gene_base_delta_correlations_graph(; daf, base_daf, gene = "C")
            @test graph.data.x.vector == Float32[0.0, 0.5]
            @test graph.data.y.vector == Float32[0.05, 0.05]
            @test graph.data.points.entities.mask == [true, false]
            return nothing
        end

        nested_test("figure_title") do
            graph = sharpened_gene_base_delta_correlations_graph(; daf, base_daf, gene = "A", figure_title = "gene A")
            @test graph.data.figure_title == "gene A"
            return nothing
        end

        nested_test("!correlated") do
            message = "no base_block correlates the gene: B\nof the daf data: base!"
            @test_throws message sharpened_gene_base_delta_correlations_graph(; daf, base_daf, gene = "B")
            return nothing
        end
    end

    nested_test("differential_expression") do
        # Gene `D` falls 10x from the X metacells to the Y ones, and `U` and the lateral `L` rise 10x. `S` rises only
        # 2x, which is significant but inside the bands. `F` has too few UMIs to be shown, and `N` isn't a marker.
        groups_daf = MemoryDaf(; name = "groups!")
        add_axis!(groups_daf, "gene", ["D", "U", "S", "L", "F", "N"])
        add_axis!(groups_daf, "metacell", ["M1", "M2", "M3", "M4"])
        set_vector!(groups_daf, "gene", "is_marker", [true, true, true, true, true, false])
        set_vector!(groups_daf, "gene", "is_lateral", [false, false, false, true, false, false])
        set_vector!(groups_daf, "metacell", "total_UMIs", UInt32[10000, 10000, 10000, 10000])
        set_matrix!(
            groups_daf,
            "gene",
            "metacell",
            "UMIs",
            UInt32[
                400 400 40 40
                40 40 400 400
                200 200 400 400
                20 20 200 200
                10 10 10 9
                300 300 300 300
            ],
        )
        x_entries = ["M1", "M2"]
        y_entries = ["M3", "M4"]

        nested_test("()") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries)
            @test graph.data.points.entities.names == ["D", "U", "S", "L"]
            @test graph.data.x.vector == Float32[0.04, 0.004, 0.02, 0.002]
            @test graph.data.y.vector == Float32[0.004, 0.04, 0.04, 0.02]
            @test graph.configuration.points_title == "gene"
            @test graph.data.x.title == "X percent"
            @test graph.data.y.title == "Y percent"
            @test graph.configuration.same_scale
            for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
                @test scale.log_base == Log10Base
                @test scale.percent
                @test scale.minimum == 0
                @test scale.maximum == Float32(MAXIMUM_GENE_FRACTION_FOR_GRAPHS)
            end

            # The lateral gene rises as much as `U` does, but it is its own color, drawn under the pertinent genes.
            @test graph.data.points.colors.vector ==
                  ["significant (pertinent)", "significant (pertinent)", "not significant", "significant (lateral)"]
            @test palette_pairs(graph.configuration.points.colors.palette) ==
                  ["not significant" => "grey", "significant (lateral)" => "blue", "significant (pertinent)" => "red"]
            @test graph.configuration.points.colors.title == "q < 0.05, fold >= 8x"
            @test graph.configuration.points.colors.legend.show

            # Every significant gene is labeled, since there are fewer of them than the labels on each side.
            @test graph.data.points.label_directions == [
                AwayFromRisingDiagonalDirection,
                AwayFromRisingDiagonalDirection,
                nothing,
                AwayFromRisingDiagonalDirection,
            ]

            diagonal_bands = graph.configuration.diagonal_bands
            @test diagonal_bands.low.offset == 1 / 8
            @test diagonal_bands.low.line.style == DashLine
            @test diagonal_bands.middle.offset == 1
            @test diagonal_bands.middle.line.style == SolidLine
            @test diagonal_bands.high.offset == 8
            @test diagonal_bands.high.line.style == DashLine

            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                  "X UMIs: 800 (<sub>10</sub>2.90)<br>Y UMIs: 80 (<sub>10</sub>1.90)<br>" *
                  "X percent: 4.00% (<sub>10</sub>0.60)<br>Y percent: 0.400% (<sub>10</sub>-0.40)<br>" *
                  "fold: 0.100 (<sub>2</sub>-3.32)<br>q value: 0.00e+00<br>is_lateral: false"
            compile_graph(graph)

            # The same report gives the same fold ratios, colors and labels.
            other_graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries)
            @test other_graph.data.points.entities.hover_lines[5].values ===
                  graph.data.points.entities.hover_lines[5].values
            @test other_graph.data.points.colors.vector === graph.data.points.colors.vector
            @test other_graph.data.points.label_directions === graph.data.points.label_directions

            # The old name of the builder still builds it.
            old_graph = differential_expression_graph(groups_daf; x_entries, y_entries)
            @test old_graph.data.points.colors.vector === graph.data.points.colors.vector
            return nothing
        end

        # The default sizes are the small fixed size of genes, since there are many of them.
        nested_test("default_sizes") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries)
            add_differential_expression_default_sizes!(graph)
            @test graph.data.points.sizes.vector === nothing
            @test graph.configuration.points.sizes.fixed == GENE_POINT_SIZE_FOR_GRAPHS
            compile_graph(graph)
            return nothing
        end

        # The genes may be sized by their UMIs pooled over both groups.
        nested_test("pooled_UMIs") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries)
            daf_fill_pooled_UMIs!(
                points_sizes_vector_fields(graph),
                groups_daf;
                pooled_entries = vcat(x_entries, y_entries),
            )
            @test graph.data.points.sizes.vector == UInt64[880, 880, 1200, 440]
            @test graph.data.points.sizes.title == "pooled UMIs"
            @test graph.configuration.points.sizes.scale.log_base == Log10Base
            @test graph.configuration.points.sizes.legend.show
            compile_graph(graph)
            return nothing
        end

        nested_test("labels_count") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, labels_count = 1)
            @test graph.data.points.label_directions ==
                  [AwayFromRisingDiagonalDirection, AwayFromRisingDiagonalDirection, nothing, nothing]
            return nothing
        end

        nested_test("!laterals") do
            genes = daf_get_is_pertinent_marker_vector(groups_daf)
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, genes)
            @test graph.data.points.entities.names == ["D", "U", "S"]
            @test graph.data.points.colors.vector == ["significant", "significant", "not significant"]
            @test palette_pairs(graph.configuration.points.colors.palette) ==
                  ["not significant" => "grey", "significant" => "red"]
            return nothing
        end

        nested_test("max_q_value") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, max_q_value = 0.01)
            @test graph.configuration.points.colors.title == "q < 0.01, fold >= 8x"
            return nothing
        end

        nested_test("titles") do
            graph = daf_differential_expression_graph(
                groups_daf;
                x_entries,
                y_entries,
                x_title = "Up",
                y_title = "Down",
                percent = false,
            )
            @test graph.data.x.title == "Up fraction"
            @test graph.data.y.title == "Down fraction"
            @test !graph.configuration.x_axis.scale.percent
            @test startswith(
                hover_lines_texts(graph.data.points.entities.hover_lines)[1],
                "Up UMIs: 800 (<sub>10</sub>2.90)<br>Down UMIs: 80 (<sub>10</sub>1.90)<br>Up fraction: ",
            )
            return nothing
        end

        # The title says which genes are shown, and the axes name the groups.
        nested_test("figure_title") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, figure_title = "markers")
            @test graph.data.figure_title == "markers"
            @test graph.data.x.title == "X percent"
            return nothing
        end

        nested_test("log_base") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, log_base = Log2Base)
            @test graph.configuration.x_axis.scale.log_base == Log2Base
            @test graph.configuration.y_axis.scale.log_base == Log2Base
            compile_graph(graph)
            return nothing
        end

        nested_test("same_scale") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, same_scale = false)
            @test !graph.configuration.same_scale
            return nothing
        end

        nested_test("maximum_fraction") do
            graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, maximum_fraction = nothing)
            for scale in (graph.configuration.x_axis.scale, graph.configuration.y_axis.scale)
                @test scale.minimum === nothing
                @test scale.maximum === nothing
            end
            return nothing
        end

        nested_test("band_fold") do
            nested_test("value") do
                graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, band_fold = 1)
                @test graph.configuration.diagonal_bands.low.offset == 1 / 2
                @test graph.configuration.diagonal_bands.middle.offset == 1
                @test graph.configuration.diagonal_bands.high.offset == 2
                @test graph.configuration.points.colors.title == "q < 0.05, fold >= 2x"
                return nothing
            end

            nested_test("fraction") do
                graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, band_fold = 2.5)
                @test graph.configuration.points.colors.title == "q < 0.05, fold >= 5.66x"
                return nothing
            end

            nested_test("nothing") do
                graph = daf_differential_expression_graph(groups_daf; x_entries, y_entries, band_fold = nothing)
                @test graph.configuration.diagonal_bands.low.offset === nothing
                @test graph.configuration.diagonal_bands.middle.offset === nothing
                @test graph.configuration.diagonal_bands.high.offset === nothing
                # Without the bands, the q value alone decides, so `S` is significant too.
                @test graph.data.points.colors.vector == [
                    "significant (pertinent)",
                    "significant (pertinent)",
                    "significant (pertinent)",
                    "significant (lateral)",
                ]
                @test graph.configuration.points.colors.title == "q < 0.05"
                compile_graph(graph)
                return nothing
            end
        end

        nested_test("!genes") do
            message = "none of the genes has 40 UMIs in the X and Y entries of the metacell\nof the daf data: groups!"
            @test_throws message daf_differential_expression_graph(groups_daf; x_entries, y_entries, genes = ["F"])
            return nothing
        end

        # `L` rises a bit less than `U`, since its fractions are smaller next to the regularization, so its fold rank
        # from the top is 2. `D` alone falls, so it is 1 from the bottom.
        nested_test("de_report_gets") do
            report = daf_get_differential_expression_report(groups_daf; x_entries, y_entries)
            @test de_report_get_significance_vector(report) ==
                  ["significant (pertinent)", "significant (pertinent)", "not significant", "significant (lateral)"]
            @test de_report_get_significance_vector(report; significant_fold = nothing) == [
                "significant (pertinent)",
                "significant (pertinent)",
                "significant (pertinent)",
                "significant (lateral)",
            ]
            @test de_report_get_fold_rank_vector(report) == [1, 1, 0, 2]
            @test de_report_get_fold_rank_vector(report; significant_fold = nothing) == [1, 1, 2, 2]
            @test de_report_get_fold_rank_vector(report) === de_report_get_fold_rank_vector(report)
            @test_throws "non-positive max_q_value: 0" de_report_get_significance_vector(report; max_q_value = 0)
            @test_throws "negative significant_fold: -1" de_report_get_fold_rank_vector(report; significant_fold = -1)
            return nothing
        end

        # The bands are apart from the rule of significance, which follows them unless given.
        nested_test("significant_fold") do
            graph = daf_differential_expression_graph(
                groups_daf;
                x_entries,
                y_entries,
                band_fold = nothing,
                significant_fold = 3,
            )
            @test graph.configuration.diagonal_bands.high.offset === nothing
            @test graph.configuration.points.colors.title == "q < 0.05, fold >= 8x"
            @test graph.data.points.colors.vector ==
                  ["significant (pertinent)", "significant (pertinent)", "not significant", "significant (lateral)"]
            return nothing
        end
    end
end
