# The category => color pairs of a categorical palette, in its order.
function palette_pairs(palette::CategoricalPalette)::Vector{Pair{String, String}}
    return palette.categories .=> palette.colors
end

# The parts of a combined categorical palette, each as `palette_part` describes it.
function palette_parts(palette::CombinedCategoricalPalette)::Vector{Any}
    return Any[palette_part(part) for part in palette.palettes]
end

# A categorical palette as its category => color pairs.
function palette_part(palette::CategoricalPalette)::Vector{Pair{String, String}}
    return palette_pairs(palette)
end

# A computed categorical palette as its categories, and the color of the empty one.
function palette_part(palette::ComputedCategoricalPalette)::Tuple{Vector{String}, Union{String, Nothing}}
    return (collect(String, palette.categories), palette.empty_color)
end

nested_test("data_sources") do
    is_read_only_array = MetacellsGraphs.DataSources.TanayLabUtilities.is_read_only_array
    daf = MemoryDaf(; name = "test!")

    add_axis!(daf, "gene", ["A", "B", "C"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3", "M4"])
    add_axis!(daf, "block", ["B1", "B2"])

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
        "metacell",
        "log_linear_fraction",
        Float32[
            1.0 2.0 2.0 3.0
            3.0 2.0 2.0 1.0
            0.0 0.0 0.0 0.0
        ],
    )
    set_vector!(daf, "metacell", "umap_x", Float32[0.0, 1.0, 2.0, 3.0])
    set_vector!(daf, "metacell", "umap_y", Float32[3.0, 2.0, 1.0, 0.0])
    set_vector!(daf, "metacell", "block", ["B1", "B1", "B2", "B2"])

    nested_test("axis_names") do
        graph = points_graph()

        nested_test("()") do
            daf_fill_axis_names_data!(points_entities(graph), daf; axis = "metacell")
            @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]
            @test isempty(graph.data.points.entities.hover_lines)
            return nothing
        end

        nested_test("entries") do
            @test daf_get_axis_entries_vector(daf; axis = "metacell", entries = [1, 3]) == ["M1", "M3"]
            @test daf_get_axis_entries_vector(daf; axis = "metacell", entries = ["M2"]) == ["M2"]
            return nothing
        end

        # Naming the same entities through several sinks names them once.
        nested_test("shared") do
            put_vector_names_data!(
                [x_axis_vector_fields(graph), points_colors_vector_fields(graph)],
                ["M1", "M2", "M3", "M4"],
            )
            @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]
            return nothing
        end
    end

    nested_test("axis_vector") do
        graph = points_graph()

        nested_test("()") do
            daf_fill_axis_vector_data!(
                x_axis_vector_fields(graph),
                daf;
                axis = "metacell",
                query_suffix = ": umap_x",
                title = "X",
            )
            @test graph.data.x.vector == Float32[0.0, 1.0, 2.0, 3.0]
            @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] == "X: 0.00"

            # Nothing is configured, because how to show a value depends on which property it is.
            @test graph.configuration.x_axis.title === nothing
            return nothing
        end

        nested_test("entries") do
            graph = points_graph()
            daf_fill_axis_vector_data!(
                x_axis_vector_fields(graph),
                daf;
                axis = "metacell",
                query_suffix = ": umap_x",
                entries = ["M1", "M3"],
                title = "X",
            )
            @test graph.data.x.vector == Float32[0.0, 2.0]
            @test graph.data.points.entities.names == ["M1", "M3"]
            return nothing
        end

        nested_test("mask") do
            graph = points_graph()
            daf_fill_axis_vector_data!(
                x_axis_vector_fields(graph),
                daf;
                axis = "metacell",
                query_suffix = ": umap_x",
                entries = [true, false, true, false],
                title = "X",
            )
            @test graph.data.x.vector == Float32[0.0, 2.0]
            @test graph.data.points.entities.names == ["M1", "M3"]
            return nothing
        end

        nested_test("hover_format") do
            graph = points_graph()
            daf_fill_axis_vector_data!(
                x_axis_vector_fields(graph),
                daf;
                axis = "metacell",
                query_suffix = ": umap_x",
                title = "X",
                hover_format = number_format(; digits = 2),
            )
            @test graph.data.x.vector == Float32[0.0, 1.0, 2.0, 3.0]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[2] == "X: 1.00"
            return nothing
        end

        # A property of what an entry belongs to is reached by naming the way there.
        nested_test("via") do
            set_vector!(daf, "block", "region", ["north", "south"])

            nested_test("()") do
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix = ": region", via = ["block"]) ==
                      ["north", "north", "south", "south"]
                return nothing
            end

            # An entry which belongs to nothing breaks the chain, and is given the `empty_value` instead.
            nested_test("empty_value") do
                add_axis!(daf, "batch", ["T1", "T2"])
                set_vector!(daf, "batch", "region", ["north", "south"])
                set_vector!(daf, "metacell", "batch", ["T1", "", "T2", ""])
                @test daf_get_axis_vector(
                    daf;
                    axis = "metacell",
                    query_suffix = ": region",
                    via = ["batch"],
                    empty_value = "none",
                ) == ["north", "none", "south", "none"]
                return nothing
            end
        end
    end

    # A repeated get of a computed query returns the same array, so a rebuilt graph shares it.
    nested_test("cached") do
        nested_test("vector") do
            query = "@ metacell : umap_x % Abs"
            vector = daf_get_vector_query(daf; query)
            @test daf_get_vector_query(daf; query) === vector
            subset = daf_get_vector_query(daf; query, entries = [false, true, true, false])
            @test subset == Float32[1.0, 2.0]
            @test is_read_only_array(subset)
            @test daf_get_vector_query(daf; query, entries = [false, true, true, false]) === subset
            return nothing
        end

        nested_test("matrix") do
            query = "@ gene @ metacell :: linear_fraction % Abs"
            matrix = daf_get_matrix_query(daf; query)
            @test daf_get_matrix_query(daf; query) === matrix
            subset = daf_get_matrix_query(daf; query, row_entries = ["A"], column_entries = ["M2"])
            @test subset == Float32[0.2;;]
            @test is_read_only_array(subset)
            @test daf_get_matrix_query(daf; query, row_entries = ["A"], column_entries = ["M2"]) === subset
            @test daf_get_matrix_query(daf; query, row_entries = ["A"]) == Float32[0.1 0.2 0.3 0.4]
            return nothing
        end

        # The entries are resolved against the names of the query's result, as names or a selection.
        nested_test("entries") do
            nested_test("vector") do
                query = "@ metacell : umap_x % Abs"
                subset = daf_get_vector_query(daf; query, entries = ["M2", "M3"])
                @test subset == Float32[1.0, 2.0]
                @test daf_get_vector_query(daf; query, entries = ["M2", "M3"]) === subset
                @test daf_get_vector_query(daf; query, entries = [false, true, true, false]) == Float32[1.0, 2.0]
                @test daf_get_vector_query(daf; query, entries = ["M1", "M2", "M3", "M4"]) ===
                      daf_get_vector_query(daf; query)
                @test_throws "the entry: M9\nisn't in the result of the query: $(query)" daf_get_vector_query(
                    daf;
                    query,
                    entries = ["M9"],
                )
                @test_throws "the selection of: 2 entries\n" daf_get_vector_query(daf; query, entries = [true, false])
                return nothing
            end

            nested_test("matrix") do
                query = "@ gene @ metacell :: linear_fraction % Abs"
                @test daf_get_matrix_query(daf; query, row_entries = [true, false, false]) == Float32[0.1 0.2 0.3 0.4]
                @test daf_get_matrix_query(daf; query, column_entries = [false, true, false, false]) ==
                      Float32[0.2; 0.3; 0.1;;]
                @test daf_get_matrix_query(daf; query, row_entries = ["A", "B", "C"]) ===
                      daf_get_matrix_query(daf; query)
                return nothing
            end
        end

        nested_test("sparse") do
            set_vector!(daf, "metacell", "sparse_x", sparsevec(Float32[0.0, 1.0, 0.0, 2.0]))
            vector = daf_get_vector_query(daf; query = "@ metacell : sparse_x")
            @test vector == Float32[0.0, 1.0, 0.0, 2.0]
            @test !issparse(vector)
            @test daf_get_vector_query(daf; query = "@ metacell : sparse_x") === vector

            set_matrix!(
                daf,
                "gene",
                "metacell",
                "sparse_m",
                sparse(Float32[0.0 1.0 0.0 0.0; 0.0 0.0 0.0 2.0; 0.0 0.0 0.0 0.0]),
            )
            matrix = daf_get_matrix_query(daf; query = "@ gene @ metacell :: sparse_m")
            @test !issparse(matrix)
            @test daf_get_matrix_query(daf; query = "@ gene @ metacell :: sparse_m") === matrix
            return nothing
        end

        # All the entries of an axis, in order, get the query's own array, however they are given.
        nested_test("whole_axis") do
            nested_test("vector") do
                query_suffix = ": umap_x % Abs"
                vector = daf_get_axis_vector(daf; axis = "metacell", query_suffix)
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix, entries = ["M1", "M2", "M3", "M4"]) ===
                      vector
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix, entries = [1, 2, 3, 4]) === vector
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix, entries = [true, true, true, true]) ===
                      vector
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix, entries = ["M2", "M1", "M3", "M4"]) ==
                      Float32[1.0, 0.0, 2.0, 3.0]
                @test daf_get_axis_vector(daf; axis = "metacell", query_suffix, entries = [true, false, true, true]) ==
                      Float32[0.0, 2.0, 3.0]
                return nothing
            end

            nested_test("matrix") do
                query_suffix = ":: linear_fraction % Abs"
                matrix = daf_get_axes_matrix(daf; rows_axis = "gene", columns_axis = "metacell", query_suffix)
                @test daf_get_axes_matrix(
                    daf;
                    rows_axis = "gene",
                    columns_axis = "metacell",
                    query_suffix,
                    row_entries = ["A", "B", "C"],
                    column_entries = [1, 2, 3, 4],
                ) === matrix
                @test daf_get_axes_matrix(
                    daf;
                    rows_axis = "gene",
                    columns_axis = "metacell",
                    query_suffix,
                    row_entries = ["A", "B", "C"],
                    column_entries = [4],
                ) == Float32[0.4; 0.1; 0.1;;]
                return nothing
            end
        end
    end

    # A side of a heatmap reaches its entities and its arrangement; a UMAP coordinate is put into neither.
    nested_test("side") do
        graph = heatmap_graph()
        put_coordinates_values!(rows_side(graph), Float32[1.0, 2.0])
        @test isempty(graph.data.rows.entities.hover_lines)
        @test graph.data.rows.arrangement.groups.vector === nothing
        return nothing
    end

    nested_test("gene_expression") do
        nested_test("vector") do
            graph = points_graph()
            daf_fill_gene_expression!(x_axis_vector_fields(graph), daf; gene = "A")
            @test graph.data.x.vector == Float32[0.1, 0.2, 0.3, 0.4]
            @test graph.data.x.title == "A percent"
            @test graph.configuration.x_axis.scale.log_base == Log10Base
            @test graph.configuration.x_axis.scale.log_regularization ==
                  Float32(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS)
            @test graph.configuration.x_axis.scale.percent
            @test graph.configuration.x_axis.scale.ticks_digits == 3
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] == "A percent: 10.0% (<sub>10</sub>1.00)"
            return nothing
        end

        nested_test("fraction") do
            graph = points_graph()
            daf_fill_gene_expression!(x_axis_vector_fields(graph), daf; gene = "A", percent = false)
            @test graph.data.x.title == "A fraction"
            @test !graph.configuration.x_axis.scale.percent
            @test graph.configuration.x_axis.scale.ticks_digits === nothing
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                  "A fraction: 0.100 (<sub>10</sub>-1.00)"

            # A log2 scale of percents keeps its exponents as they are.
            graph = points_graph()
            daf_fill_gene_expression!(x_axis_vector_fields(graph), daf; gene = "A", log_base = Log2Base)
            @test graph.configuration.x_axis.scale.ticks_digits === nothing
            return nothing
        end

        nested_test("colors") do
            graph = points_graph()
            daf_fill_gene_expression!(points_colors_vector_fields(graph), daf; gene = "C")
            @test graph.data.points.colors.vector == Float32[0.0, 0.1, 0.0, 0.1]
            @test graph.data.points.colors.title == "C percent"
            @test graph.configuration.points.colors.scale.percent
            @test graph.configuration.points.colors.scale.log_base == Log10Base
            @test graph.configuration.points.colors.palette.name == "WtYlOrRdDm"
            @test graph.configuration.points.colors.scale.minimum == 0
            @test graph.configuration.points.colors.legend.show
            return nothing
        end

        nested_test("!regularization") do
            graph = points_graph()
            @test_throws "gene_fraction_regularization: must not be negative, got: -1.0" daf_fill_gene_expression!(
                x_axis_vector_fields(graph),
                daf;
                gene = "A",
                gene_fraction_regularization = -1,
            )
            return nothing
        end

        nested_test("matrix") do
            nested_test("genes") do
                graph = heatmap_graph()
                daf_fill_genes_expression_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2])
                @test graph.data.entries.matrix == Float32[0.1 0.2 0.3 0.4; 0.4 0.3 0.2 0.1]
                @test graph.data.rows.entities.names == ["A", "B"]
                @test graph.data.columns.entities.names == ["M1", "M2", "M3", "M4"]
                @test hover_lines_texts(graph.data.cells.hover_lines)[1, 1] == "percent: 10.0% (<sub>10</sub>1.00)"
                @test graph.configuration.entries.colors.scale.log_base == Log10Base
                @test graph.configuration.entries.colors.scale.percent
                return nothing
            end

            nested_test("entries") do
                graph = heatmap_graph()
                daf_fill_genes_expression_matrix!(entries_matrix_fields(graph), daf; entries = ["M1", "M3"])
                @test graph.data.entries.matrix == Float32[0.1 0.3; 0.4 0.2; 0.0 0.0]
                @test graph.data.rows.entities.names == ["A", "B", "C"]
                @test graph.data.columns.entities.names == ["M1", "M3"]
                return nothing
            end

            nested_test("mask") do
                graph = heatmap_graph()
                daf_fill_genes_expression_matrix!(
                    entries_matrix_fields(graph),
                    daf;
                    genes = [true, true, false],
                    entries = BitVector([true, false, true, false]),
                )
                @test graph.data.entries.matrix == Float32[0.1 0.3; 0.4 0.2]
                @test graph.data.rows.entities.names == ["A", "B"]
                @test graph.data.columns.entities.names == ["M1", "M3"]
                return nothing
            end

            # Asking for everything takes no slice at all, so the matrix is used as the repository holds it.
            nested_test("all") do
                graph = heatmap_graph()
                daf_fill_genes_expression_matrix!(entries_matrix_fields(graph), daf)
                @test graph.data.entries.matrix == Float32[0.1 0.2 0.3 0.4; 0.4 0.3 0.2 0.1; 0.0 0.1 0.0 0.1]
                @test graph.data.rows.entities.names == ["A", "B", "C"]
                return nothing
            end
        end
    end

    nested_test("axes_matrix") do
        graph = heatmap_graph()
        daf_fill_axes_matrix_data!(
            entries_matrix_fields(graph),
            daf;
            rows_axis = "gene",
            columns_axis = "metacell",
            query_suffix = ":: linear_fraction",
            title = "fraction",
        )
        @test graph.data.entries.matrix[1, :] == Float32[0.1, 0.2, 0.3, 0.4]
        @test graph.data.rows.entities.names == ["A", "B", "C"]
        @test graph.data.columns.entities.names == ["M1", "M2", "M3", "M4"]
        @test hover_lines_texts(graph.data.cells.hover_lines)[1, 1] == "fraction: 0.100"

        # Nothing is configured, because how to show a value depends on which property it is.
        @test graph.configuration.entries.colors.palette === nothing

        graph = heatmap_graph()
        daf_fill_axes_matrix_data!(
            entries_matrix_fields(graph),
            daf;
            rows_axis = "gene",
            columns_axis = "metacell",
            query_suffix = ":: linear_fraction",
            hover_format = percent_format(; digits = 0),
        )
        @test hover_lines_texts(graph.data.cells.hover_lines)[1, 1] == "10%"
        return nothing
    end

    nested_test("genes_fold") do
        graph = heatmap_graph()

        nested_test("()") do
            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2], significant_fold = nothing)
            @test graph.data.entries.matrix[1, :] == Float32[0.5, 1.0, 1.0, 2.0]
            @test graph.data.entries.matrix[2, :] == Float32[2.0, 1.0, 1.0, 0.5]
            @test hover_lines_texts(graph.data.cells.hover_lines)[1, 1] == "fold from median: 0.500 (<sub>2</sub>-1.00)"
            @test graph.data.rows.entities.names == ["A", "B"]
            @test graph.configuration.entries.colors.palette.name == "BuWtRd"
            @test graph.configuration.entries.colors.legend.show
            @test graph.configuration.entries.colors.scale.log_base == Log2Base
            @test graph.configuration.entries.colors.scale.minimum == 2.0^-MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS
            @test graph.configuration.entries.colors.scale.maximum == 2.0^MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS
            return nothing
        end

        # The folds of both genes reach 1 and no further, so both are significant at the default 1, and pruned entirely
        # at 1.5.
        nested_test("significant") do
            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2])
            @test graph.data.entries.matrix[1, :] == Float32[0.5, 1.0, 1.0, 2.0]
            return nothing
        end

        nested_test("insignificant") do
            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2], significant_fold = 1.5)
            @test all(graph.data.entries.matrix .== 1)
            return nothing
        end

        # A subset of the entries has the median of its own entries.
        nested_test("entries") do
            daf_fill_genes_fold_matrix!(
                entries_matrix_fields(graph),
                daf;
                genes = [1, 2],
                entries = [1, 4],
                significant_fold = nothing,
            )
            @test graph.data.entries.matrix[1, :] == Float32[0.5, 2.0]

            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2], entries = [1, 4])
            @test graph.data.entries.matrix[1, :] == Float32[0.5, 2.0]

            ratio_per_gene_per_entry = graph.data.entries.matrix
            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2], entries = [1, 4])
            @test graph.data.entries.matrix === ratio_per_gene_per_entry

            @test daf_get_genes_fold_matrix(daf; genes = [1, 2], entries = [1, 4]) ===
                  daf_get_genes_fold_matrix(daf; genes = [1, 2], entries = [1, 4])
            return nothing
        end

        # The folds of all the entries are a cached query, so a repeated get of dense folds returns the same folds.
        nested_test("cached") do
            @test daf_get_genes_fold_matrix(daf; significant_fold = nothing) ===
                  daf_get_genes_fold_matrix(daf; significant_fold = nothing)
            return nothing
        end

        nested_test("!minimal_fold") do
            @test_throws "minimal_fold: 2.0 is above the significant_fold: 1.5" daf_fill_genes_fold_matrix!(
                entries_matrix_fields(graph),
                daf;
                genes = [1, 2],
                significant_fold = 1.5,
                minimal_fold = 2.0,
            )
            return nothing
        end

        nested_test("max_fold") do
            daf_fill_genes_fold_matrix!(entries_matrix_fields(graph), daf; genes = [1, 2], max_fold = 2)
            @test graph.configuration.entries.colors.scale.minimum == 0.25
            return nothing
        end

        nested_test("!max_fold") do
            @test_throws "max_fold: must be positive, got: 0" daf_fill_genes_fold_matrix!(
                entries_matrix_fields(graph),
                daf;
                genes = [1, 2],
                max_fold = 0,
            )
            return nothing
        end
    end

    nested_test("umap") do
        graph = points_graph()
        daf_fill_umap!(x_axis_vector_fields(graph), daf; coordinate = "x")
        @test graph.data.x.vector == Float32[0.0, 1.0, 2.0, 3.0]
        @test graph.data.x.title == "umap_x"
        @test graph.configuration.x_axis.position == EdgePosition
        @test !graph.configuration.x_axis.show_ticks
        @test !graph.configuration.x_axis.show_grid
        @test graph.data.points.entities.names == ["M1", "M2", "M3", "M4"]

        # A UMAP coordinate is the arbitrary output of the projection, so it says nothing in a hover.
        @test isempty(graph.data.points.entities.hover_lines)

        daf_fill_umap!(y_axis_vector_fields(graph), daf; coordinate = "y")
        @test graph.data.y.vector == Float32[3.0, 2.0, 1.0, 0.0]
        return nothing
    end

    nested_test("type") do
        # Not in sorted order, so the palette's order shows it follows the axis.
        add_axis!(daf, "type", ["Y", "X"])
        set_vector!(daf, "metacell", "type", ["X", "X", "Y", "Y"])
        set_vector!(daf, "type", "color", ["blue", "red"])
        set_vector!(daf, "block", "type", ["X", "Y"])

        nested_test("()") do
            graph = points_graph()
            daf_fill_type!(points_colors_vector_fields(graph), daf)
            @test graph.data.points.colors.vector == ["X", "X", "Y", "Y"]
            @test graph.data.points.colors.title == "type"
            @test graph.configuration.points.colors.legend.show
            @test hover_lines_texts(graph.data.points.entities.hover_lines) ==
                  ["type: X", "type: X", "type: Y", "type: Y"]
            return nothing
        end

        nested_test("!show_legend") do
            graph = points_graph()
            daf_fill_type!(points_colors_vector_fields(graph), daf; show_legend = false)
            @test !graph.configuration.points.colors.legend.show
            return nothing
        end

        # The types have a `color` vector, so the palette uses it, in the order of the type axis. An entry with no type
        # is given a color of its own, so that it is still drawn.
        nested_test("colors") do
            @test palette_pairs(daf_get_category_colors(daf; axis = "type")) ==
                  ["Y" => "blue", "X" => "red", "" => EMPTY_CATEGORY_COLOR]
            @test palette_pairs(daf_get_category_colors(daf; axis = "type", empty_color = nothing)) ==
                  ["Y" => "blue", "X" => "red"]
            @test palette_pairs(daf_get_type_colors(daf; empty_color = nothing)) == ["Y" => "blue", "X" => "red"]
            return nothing
        end

        # The type of the block of the metacell is reached by naming the way there.
        nested_test("via") do
            @test daf_get_type_vector(daf; axis = "metacell", via = ["block"]) == ["X", "X", "Y", "Y"]
            return nothing
        end

        # Every keyword of the type fill passes through to the category fill.
        nested_test("keywords") do
            graph = points_graph()
            daf_fill_type!(
                points_colors_vector_fields(graph),
                daf;
                axis = "metacell",
                entries = ["M1", "M3"],
                via = nothing,
                type_property = "type",
                title = "kind",
                empty_value = "",
                colors_axis = "type",
                empty_color = nothing,
                show_legend = false,
            )
            @test graph.data.points.colors.vector == ["X", "Y"]
            @test Dict(palette_pairs(graph.configuration.points.colors.palette)) == Dict("X" => "red", "Y" => "blue")
            @test graph.data.points.colors.title == "kind"
            @test !graph.configuration.points.colors.legend.show
            return nothing
        end

        # The palette of a generic category is of the axis named after its property, unless told otherwise.
        nested_test("generic") do
            graph = points_graph()
            daf_fill_category!(points_colors_vector_fields(graph), daf; axis = "metacell", property = "type")
            @test graph.data.points.colors.vector == ["X", "X", "Y", "Y"]
            @test palette_pairs(graph.configuration.points.colors.palette) == palette_pairs(daf_get_type_colors(daf))
            @test graph.data.points.colors.title == "type"
            return nothing
        end

        # The type data sources show the default type axis, which the `default_type` scalar names.
        nested_test("default_type") do
            add_axis!(daf, "manual", ["P", "Q"])
            set_vector!(daf, "metacell", "manual", ["P", "Q", "Q", "P"])
            set_vector!(daf, "manual", "color", ["green", "yellow"])

            nested_test("()") do
                @test daf_get_default_type(daf) == "type"
                return nothing
            end

            nested_test("manual") do
                set_scalar!(daf, "default_type", "manual")
                @test daf_get_default_type(daf) == "manual"
                @test daf_get_type_axes(daf; axis = "metacell") == ["manual"]
                @test daf_get_type_vector(daf) == ["P", "Q", "Q", "P"]
                @test palette_pairs(daf_get_type_colors(daf; empty_color = nothing)) ==
                      ["P" => "green", "Q" => "yellow"]
                graph = points_graph()
                daf_fill_type!(points_colors_vector_fields(graph), daf)
                @test graph.data.points.colors.vector == ["P", "Q", "Q", "P"]
                @test palette_pairs(graph.configuration.points.colors.palette) ==
                      palette_pairs(daf_get_type_colors(daf))
                @test graph.data.points.colors.title == "manual"
                return nothing
            end

            # The `type` axis is still a type axis when its scalar says so.
            nested_test("marked") do
                set_scalar!(daf, "default_type", "manual")
                set_scalar!(daf, "type_is_type", true)
                @test daf_get_type_axes(daf; axis = "metacell") == ["manual", "type"]
                return nothing
            end

            nested_test("type_property") do
                set_scalar!(daf, "default_type", "manual")
                graph = points_graph()
                daf_fill_type!(points_colors_vector_fields(graph), daf; type_property = "type")
                @test graph.data.points.colors.vector == ["X", "X", "Y", "Y"]
                @test graph.data.points.colors.title == "type"
                @test daf_get_type_vector(daf; type_property = "type") == ["X", "X", "Y", "Y"]
                @test palette_pairs(daf_get_type_colors(daf; type_property = "type", empty_color = nothing)) ==
                      ["Y" => "blue", "X" => "red"]
                return nothing
            end

            nested_test("!string") do
                set_scalar!(daf, "default_type", 1)
                @test_throws "the scalar: default_type is not a String: 1" daf_get_default_type(daf)
                return nothing
            end
        end

        nested_test("axes") do
            # The `type` axis is a type axis without a scalar saying so.
            nested_test("()") do
                @test daf_get_type_axes(daf; axis = "metacell") == ["type"]
                @test daf_get_type_axes(daf; axis = "block") == ["type"]
                return nothing
            end

            nested_test("!type") do
                set_scalar!(daf, "type_is_type", false)
                @test daf_get_type_axes(daf; axis = "metacell") == String[]
                return nothing
            end

            # A marked type axis is offered only on the axes which have a vector named after it.
            nested_test("marked") do
                add_axis!(daf, "manual", ["P", "Q"])
                set_vector!(daf, "metacell", "manual", ["P", "Q", "Q", "P"])
                set_scalar!(daf, "manual_is_type", true)
                @test daf_get_type_axes(daf; axis = "metacell") == ["manual", "type"]
                @test daf_get_type_axes(daf; axis = "block") == ["type"]
                return nothing
            end

            nested_test("unmarked") do
                add_axis!(daf, "manual", ["P", "Q"])
                set_vector!(daf, "metacell", "manual", ["P", "Q", "Q", "P"])
                @test daf_get_type_axes(daf; axis = "metacell") == ["type"]
                return nothing
            end

            nested_test("!bool") do
                add_axis!(daf, "manual", ["P", "Q"])
                set_scalar!(daf, "manual_is_type", 1)
                @test_throws "the scalar: manual_is_type is not a Bool: 1" daf_get_type_axes(daf; axis = "metacell")
                return nothing
            end

            # The group of the type of each entry is reached through the type.
            nested_test("groups") do
                add_axis!(daf, "system", ["S1", "S2"])
                set_vector!(daf, "type", "system", ["S2", "S1"])

                nested_test("()") do
                    set_scalar!(daf, "system_is_type_group", true)
                    @test daf_get_type_group_axes(daf; type_axis = "type") == ["system"]
                    @test daf_get_category_vector(daf; axis = "metacell", property = "system", via = ["type"]) ==
                          ["S1", "S1", "S2", "S2"]
                    return nothing
                end

                nested_test("unmarked") do
                    @test daf_get_type_group_axes(daf; type_axis = "type") == String[]
                    return nothing
                end

                nested_test("!marked") do
                    set_scalar!(daf, "system_is_type_group", false)
                    @test daf_get_type_group_axes(daf; type_axis = "type") == String[]
                    return nothing
                end

                # The type `X` of `S1` has the name of another group, so it is reported, and the axis is still offered.
                nested_test("ambiguous") do
                    delete_axis!(daf, "system")
                    add_axis!(daf, "system", ["S1", "X"])
                    set_vector!(daf, "type", "system", ["X", "S1"]; overwrite = true)
                    set_scalar!(daf, "system_is_type_group", true)
                    @test (@test_logs (:warn, r"the type: X of the system: S1") daf_get_type_group_axes(
                        daf;
                        type_axis = "type",
                    )) == ["system"]
                    return nothing
                end
            end
        end

        # Focused on `S1`, the type `X` is shown, and the type `Y` is shown as its group `S2`.
        nested_test("focused") do
            add_axis!(daf, "system", ["S1", "S2"])
            set_vector!(daf, "system", "color", ["green", "purple"])
            set_vector!(daf, "type", "system", ["S2", "S1"])

            nested_test("()") do
                @test daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S1",
                ) == ["X", "X", "S2", "S2"]
                @test daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S1",
                ) === daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S1",
                )
                @test palette_parts(
                    daf_get_focused_type_colors(daf; type_axis = "type", group_axis = "system", group = "S1"),
                ) == [["S2" => EMPTY_CATEGORY_COLOR], ["Y" => "blue", "X" => "red"], ["" => EMPTY_CATEGORY_COLOR]]
                return nothing
            end

            nested_test("color_other_groups") do
                @test palette_parts(
                    daf_get_focused_type_colors(
                        daf;
                        type_axis = "type",
                        group_axis = "system",
                        group = "S1",
                        color_other_groups = true,
                        empty_color = nothing,
                    ),
                ) == [["S1" => "green", "S2" => "purple"], ["Y" => "blue", "X" => "red"]]
                return nothing
            end

            nested_test("via") do
                @test daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S2",
                    via = ["block"],
                ) == ["S1", "S1", "Y", "Y"]
                return nothing
            end

            nested_test("fill") do
                graph = points_graph()
                daf_fill_focused_type!(
                    points_colors_vector_fields(graph),
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S1",
                    color_other_groups = true,
                )
                @test graph.data.points.colors.vector == ["X", "X", "S2", "S2"]
                @test palette_parts(graph.configuration.points.colors.palette) ==
                      [["S1" => "green", "S2" => "purple"], ["Y" => "blue", "X" => "red"], ["" => EMPTY_CATEGORY_COLOR]]
                @test graph.data.points.colors.title == "type"
                @test hover_lines_texts(graph.data.points.entities.hover_lines) ==
                      ["type: X", "type: X", "type: S2", "type: S2"]
                return nothing
            end

            nested_test("!group") do
                @test_throws "unknown system: S3" daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "system",
                    group = "S3",
                )
                return nothing
            end

            # The type `Y` of `L1` has the same name as the other group `Y`, so a value `Y` could be either. It is drawn
            # as the type, but the graph still works.
            nested_test("ambiguous") do
                add_axis!(daf, "lineage", ["L1", "Y"])
                set_vector!(daf, "type", "lineage", ["L1", "Y"])
                @test daf_get_focused_type_vector(
                    daf;
                    axis = "metacell",
                    type_axis = "type",
                    group_axis = "lineage",
                    group = "L1",
                ) == ["Y", "Y", "Y", "Y"]
                @test palette_parts(
                    daf_get_focused_type_colors(daf; type_axis = "type", group_axis = "lineage", group = "L1"),
                ) == [["Y" => EMPTY_CATEGORY_COLOR], ["Y" => "blue", "X" => "red"], ["" => EMPTY_CATEGORY_COLOR]]
                return nothing
            end
        end

        # The order is a property of the type, so all the entries of a type get the same number. The numbers are used
        # as they are, since the groups are laid out in the order of their numbers.
        nested_test("global_flow_order") do
            set_vector!(daf, "type", "global_flow_order", UInt32[5, 9])

            nested_test("()") do
                graph = heatmap_graph()
                daf_fill_global_flow_order!(columns_groups_vector_data_fields(graph), daf)
                @test graph.data.columns.arrangement.groups.vector == UInt32[9, 9, 5, 5]
                @test graph.data.columns.entities.names == ["M1", "M2", "M3", "M4"]
                return nothing
            end

            # The order is of the default type axis.
            nested_test("default_type") do
                add_axis!(daf, "manual", ["P", "Q"])
                set_vector!(daf, "metacell", "manual", ["P", "Q", "Q", "P"])
                set_vector!(daf, "manual", "global_flow_order", UInt32[2, 1])
                set_scalar!(daf, "default_type", "manual")
                @test daf_get_global_flow_order_vector(daf) == UInt32[2, 1, 1, 2]
                @test daf_get_global_flow_order_vector(daf; type_property = "type") == UInt32[9, 9, 5, 5]
                return nothing
            end
        end
    end

    nested_test("block") do
        nested_test("groups") do
            graph = heatmap_graph()
            daf_fill_block!(columns_groups_vector_data_fields(graph), daf)
            @test graph.data.columns.arrangement.groups.vector == ["B1", "B1", "B2", "B2"]
            @test hover_lines_texts(graph.data.columns.entities.hover_lines) ==
                  ["block: B1", "block: B1", "block: B2", "block: B2"]
            return nothing
        end

        nested_test("annotation") do
            graph = heatmap_graph()
            index = add_columns_annotation!(graph)
            daf_fill_block!(columns_annotations_colors_vector_fields(graph; index), daf)
            annotation = graph.data.columns.annotations[1]
            @test annotation.values.vector == ["B1", "B1", "B2", "B2"]
            @test palette_part(annotation.colors.palette) == palette_part(daf_get_category_colors(daf; axis = "block"))
            @test annotation.values.title == "block"
            @test !annotation.colors.legend.show
            return nothing
        end

        # The blocks have no `color` vector, so each block is given a color computed when the graph is drawn, and an
        # entry with no block is given a color which is not one of them. A computed palette colors only the empty value
        # `""` this way, so another empty value is given its color by a palette of its own.
        nested_test("colors") do
            @test palette_part(daf_get_category_colors(daf; axis = "block")) == (["B1", "B2", ""], EMPTY_CATEGORY_COLOR)
            @test palette_part(daf_get_category_colors(daf; axis = "block", empty_color = nothing)) ==
                  (["B1", "B2"], nothing)
            @test palette_parts(daf_get_category_colors(daf; axis = "block", empty_value = "none")) ==
                  [(["B1", "B2"], nothing), ["none" => EMPTY_CATEGORY_COLOR]]
            @test palette_part(daf_get_block_colors(daf)) == (["B1", "B2", ""], EMPTY_CATEGORY_COLOR)
            return nothing
        end
    end

    # A fill which isn't given its entries fills the entries its sinks are already named after.
    nested_test("named_entries") do
        nested_test("vector") do
            graph = heatmap_graph()
            daf_fill_genes_expression_matrix!(
                entries_matrix_fields(graph),
                daf;
                genes = ["A", "C"],
                entries = ["M2", "M4"],
            )
            daf_fill_block!(
                columns_annotations_colors_vector_fields(graph; index = add_columns_annotation!(graph)),
                daf,
            )
            @test graph.data.columns.annotations[1].values.vector == ["B1", "B2"]
            @test graph.data.columns.entities.names == ["M2", "M4"]
            return nothing
        end

        nested_test("matrix") do
            graph = heatmap_graph()
            put_matrix_names_data!(
                entries_matrix_fields(graph);
                name_per_row = ["C", "A"],
                name_per_column = ["M3", "M1"],
            )
            daf_fill_genes_expression_matrix!(entries_matrix_fields(graph), daf)
            @test graph.data.entries.matrix == Float32[0.0 0.0; 0.3 0.1]
            @test graph.data.rows.entities.names == ["C", "A"]
            @test graph.data.columns.entities.names == ["M3", "M1"]
            return nothing
        end

        # Given entries are used as they are, and must be the entries the entities are already named after.
        nested_test("given") do
            graph = points_graph()
            daf_fill_axis_names_data!(points_entities(graph), daf; axis = "metacell", entries = ["M3", "M4"])
            daf_fill_block!(points_colors_vector_fields(graph), daf; entries = ["M3", "M4"])
            @test graph.data.points.colors.vector == ["B2", "B2"]
            @test graph.data.points.entities.names == ["M3", "M4"]
            return nothing
        end

        nested_test("!given") do
            graph = points_graph()
            daf_fill_axis_names_data!(points_entities(graph), daf; axis = "metacell", entries = ["M1", "M2"])
            @test_throws "the entities already have other names" daf_fill_block!(
                points_colors_vector_fields(graph),
                daf;
                entries = ["M3", "M4"],
            )
            return nothing
        end

        nested_test("different") do
            graph = points_graph()
            other = points_graph()
            daf_fill_axis_names_data!(points_entities(graph), daf; axis = "metacell", entries = ["M1", "M2"])
            daf_fill_axis_names_data!(points_entities(other), daf; axis = "metacell", entries = ["M3", "M4"])
            @test_throws "the sinks have entities with different names" daf_fill_block!(
                (points_colors_vector_fields(graph), points_colors_vector_fields(other)),
                daf,
            )
            return nothing
        end
    end

    nested_test("boolean") do
        set_vector!(daf, "gene", "is_skeleton", [true, false, true])

        nested_test("generic") do
            graph = heatmap_graph()
            index = add_rows_annotation!(graph)
            daf_fill_boolean!(
                rows_annotations_colors_vector_fields(graph; index),
                daf;
                axis = "gene",
                property = "is_skeleton",
            )
            @test graph.data.rows.annotations[1].values.vector == ["true", "false", "true"]
            @test graph.data.rows.annotations[1].values.title == "is_skeleton"
            @test Dict(palette_pairs(graph.data.rows.annotations[1].colors.palette)) ==
                  Dict("true" => "black", "false" => "lightgrey")
            @test !graph.data.rows.annotations[1].colors.legend.show
            return nothing
        end

        # Every keyword of the Boolean bucket passes through a generated data source.
        nested_test("keywords") do
            graph = heatmap_graph()
            index = add_rows_annotation!(graph)
            daf_fill_is_skeleton!(
                rows_annotations_colors_vector_fields(graph; index),
                daf;
                axis = "gene",
                entries = ["A", "B"],
                via = nothing,
                title = "skeleton!",
                empty_value = false,
                show_legend = true,
            )
            @test graph.data.rows.annotations[1].values.vector == ["true", "false"]
            @test graph.data.rows.annotations[1].values.title == "skeleton!"
            @test graph.data.rows.annotations[1].colors.legend.show
            @test daf_get_is_skeleton_vector(daf) == [true, false, true]
            return nothing
        end

        # A Boolean is fetched as it is, so it serves as a mask as well as colors.
        nested_test("mask") do
            graph = points_graph()
            put_vector_mask_data!(points_entities(graph), daf_get_is_skeleton_vector(daf))
            @test graph.data.points.entities.mask == [true, false, true]
            return nothing
        end

        # A property named `gene.<name>` holds names of genes, so a `via` through it reaches a property of a gene. A
        # module with no anchor gene breaks the chain, and gets the `empty_value`.
        nested_test("anchor") do
            set_vector!(daf, "gene", "is_marker", [true, false, true])
            add_axis!(daf, "module", ["P", "Q", "R", "S"])
            set_vector!(daf, "module", "gene.anchor", ["C", "B", "A", ""])
            @test daf_get_is_marker_vector(daf; axis = "module", via = ["gene.anchor"]) == [true, false, true, false]
            @test daf_get_is_marker_vector(daf; axis = "module", via = ["gene.anchor"], entries = ["Q", "R"]) ==
                  [false, true]
            @test daf_get_is_marker_vector(daf; axis = "module", via = ["gene.anchor"], empty_value = true) ==
                  [true, false, true, true]

            graph = heatmap_graph()
            index = add_rows_annotation!(graph)
            daf_fill_is_marker!(
                rows_annotations_colors_vector_fields(graph; index),
                daf;
                axis = "module",
                via = ["gene.anchor"],
            )
            @test graph.data.rows.annotations[1].values.vector == ["true", "false", "true", "false"]
            @test graph.data.rows.entities.names == ["P", "Q", "R", "S"]

            other_graph = heatmap_graph()
            other_index = add_rows_annotation!(other_graph)
            daf_fill_is_marker!(
                rows_annotations_colors_vector_fields(other_graph; index = other_index),
                daf;
                axis = "module",
                via = ["gene.anchor"],
            )
            @test other_graph.data.rows.annotations[1].values.vector === graph.data.rows.annotations[1].values.vector
            return nothing
        end
    end

    nested_test("counts") do
        set_vector!(daf, "metacell", "total_UMIs", UInt32[100, 200, 300, 400])
        set_vector!(daf, "metacell", "n_cells", UInt32[10, 20, 30, 40])
        set_vector!(daf, "block", "total_UMIs", UInt32[300, 700])
        set_vector!(daf, "block", "n_cells", UInt32[30, 70])
        set_vector!(daf, "block", "n_metacells", UInt32[2, 2])

        nested_test("total_UMIs") do
            graph = points_graph()
            daf_fill_total_UMIs!(points_colors_vector_fields(graph), daf)
            @test graph.data.points.colors.vector == UInt32[100, 200, 300, 400]
            @test graph.data.points.colors.title == "total_UMIs"
            @test graph.configuration.points.colors.palette.name == "YlOrRd_r"
            @test graph.configuration.points.colors.legend.show
            @test graph.configuration.points.colors.scale.log_base == Log10Base
            @test graph.configuration.points.colors.scale.log_regularization == 1
            @test graph.configuration.points.colors.scale.minimum === nothing
            return nothing
        end

        nested_test("sizes") do
            graph = points_graph()
            daf_fill_total_UMIs!(points_sizes_vector_fields(graph), daf)
            @test graph.data.points.sizes.vector == UInt32[100, 200, 300, 400]
            @test graph.data.points.sizes.title == "total_UMIs"
            @test graph.configuration.points.sizes.legend.show
            @test graph.configuration.points.sizes.scale.log_base == Log10Base
            @test graph.configuration.points.sizes.scale.log_regularization == 1
            return nothing
        end

        # A fixed size is configuration, not data, and applies only to sizes.
        nested_test("fixed") do
            graph = points_graph()
            put_fixed_size_configuration!(points_sizes_vector_fields(graph); size = 8)
            @test graph.configuration.points.sizes.fixed == 8
            @test graph.data.points.sizes.vector === nothing
            @test_throws "a fixed size applies only to sizes" put_fixed_size_configuration!(
                x_axis_vector_fields(graph);
                size = 8,
            )
            return nothing
        end

        nested_test("linear") do
            graph = points_graph()
            daf_fill_total_UMIs!(points_sizes_vector_fields(graph), daf; log_base = nothing)
            @test graph.configuration.points.sizes.scale.log_base === nothing
            @test graph.configuration.points.sizes.scale.log_regularization == 0
            return nothing
        end

        nested_test("n_cells") do
            graph = points_graph()
            daf_fill_n_cells!(points_colors_vector_fields(graph), daf)
            @test graph.data.points.colors.vector == UInt32[10, 20, 30, 40]
            return nothing
        end

        # Every keyword of the size bucket passes through a generated data source.
        nested_test("keywords") do
            graph = points_graph()
            daf_fill_n_cells!(
                points_colors_vector_fields(graph),
                daf;
                axis = "block",
                entries = ["B2"],
                via = nothing,
                title = "cells!",
                empty_value = 1,
                show_legend = false,
                log_base = Log2Base,
                hover_format = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS,
            )
            @test graph.data.points.colors.vector == UInt32[70]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] == "cells!: 70.0 (<sub>2</sub>6.13)"
            @test graph.data.points.colors.title == "cells!"
            @test !graph.configuration.points.colors.legend.show
            @test graph.configuration.points.colors.scale.log_base == Log2Base
            @test daf_get_n_cells_vector(daf; axis = "block") == UInt32[30, 70]
            return nothing
        end

        nested_test("generic") do
            graph = points_graph()
            daf_fill_size!(points_colors_vector_fields(graph), daf; axis = "metacell", property = "n_cells")
            @test graph.data.points.colors.vector == UInt32[10, 20, 30, 40]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] == "n_cells: 10 (<sub>10</sub>1.00)"
            @test graph.data.points.colors.title == "n_cells"
            @test graph.configuration.points.colors.scale.log_base == Log10Base
            return nothing
        end

        nested_test("n_metacells") do
            graph = points_graph()
            daf_fill_n_metacells!(points_colors_vector_fields(graph), daf; axis = "block")
            @test graph.data.points.colors.vector == UInt32[2, 2]
            return nothing
        end

        nested_test("means") do
            nested_test("blocks") do
                graph = points_graph()
                daf_fill_mean_cells_per_metacell!(x_axis_vector_fields(graph), daf; axis = "block")
                daf_fill_mean_total_UMIs_per_metacell!(y_axis_vector_fields(graph), daf; axis = "block")
                @test graph.data.x.vector == Float32[15.0, 35.0]
                @test graph.data.y.vector == Float32[150.0, 350.0]
                @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                      "mean cells per metacell: 15.0 (<sub>10</sub>1.18)<br>" *
                      "mean UMIs per metacell: 150.0 (<sub>10</sub>2.18)"
                @test graph.data.x.title == "mean cells per metacell"
                @test graph.data.y.title == "mean UMIs per metacell"
                @test daf_get_mean_cells_per_metacell_vector(daf; entries = ["B2"]) ===
                      daf_get_mean_cells_per_metacell_vector(daf; entries = ["B2"])
                @test daf_get_mean_total_UMIs_per_metacell_vector(daf; entries = ["B2"]) ===
                      daf_get_mean_total_UMIs_per_metacell_vector(daf; entries = ["B2"])
                return nothing
            end

            nested_test("metacells") do
                graph = points_graph()
                daf_fill_mean_total_UMIs_per_cell!(points_colors_vector_fields(graph), daf)
                @test graph.data.points.colors.vector == Float32[10.0, 10.0, 10.0, 10.0]
                @test graph.data.points.colors.title == "mean UMIs per cell"
                @test daf_get_mean_total_UMIs_per_cell_vector(daf; entries = ["M1"]) ===
                      daf_get_mean_total_UMIs_per_cell_vector(daf; entries = ["M1"])
                return nothing
            end
        end
    end

    # The names without the kind prefix, and the sharpened names with the `daf_` prefix, are aliases.
    nested_test("aliases") do
        @test fill_n_cells! === daf_fill_n_cells!
        @test get_n_cells_vector === daf_get_n_cells_vector
        @test get_type_colors === daf_get_type_colors
        @test daf_fill_gene_correlation_change! === sharpened_fill_gene_correlation_change!
        @test get_gene_correlation_change_vector === sharpened_get_gene_correlation_change_vector
        return nothing
    end

    # The fills are documented, so their defaults can be read (e.g. by the widgets, to show them).
    nested_test("defaults") do
        function_default = MetacellsGraphs.DataSources.TanayLabUtilities.function_default
        @test function_default(daf_fill_n_cells!, :show_legend) == true
        @test function_default(daf_fill_n_cells!, :log_base) == Log10Base
        @test function_default(daf_fill_is_lateral!, :show_legend) == false
        @test function_default(daf_fill_type!, :show_legend) == true
        @test function_default(daf_fill_gene_expression!, :log_base) == Log10Base
        @test function_default(daf_fill_gene_expression!, :percent) == true
        @test function_default(daf_fill_genes_expression_matrix!, :percent) == true
        @test function_default(daf_fill_mean_cells_per_metacell!, :log_base) == Log10Base
        @test function_default(daf_fill_boolean!, :show_legend) == false
        return nothing
    end

    nested_test("gene_selection") do
        set_vector!(daf, "gene", "marker_rank", UInt32[1, 2, typemax(UInt32)])
        set_vector!(daf, "gene", "is_skeleton", [true, false, true])
        @test daf_get_top_marker_gene_indices(daf; markers_count = 100) == [1, 2]
        @test daf_get_top_marker_gene_indices(daf; markers_count = 1) == [1]
        @test daf_get_skeleton_gene_indices(daf) == [1, 3]
        @test daf_get_top_marker_gene_names(daf; markers_count = 100) == ["A", "B"]
        @test daf_get_top_marker_gene_names(daf; markers_count = 1) == ["A"]
        @test daf_get_skeleton_gene_names(daf) == ["A", "C"]

        # The gene lists are cached queries, so a repeated get returns the same vector.
        @test daf_get_top_marker_gene_indices(daf; markers_count = 1) ===
              daf_get_top_marker_gene_indices(daf; markers_count = 1)
        @test daf_get_skeleton_gene_indices(daf) === daf_get_skeleton_gene_indices(daf)
        @test daf_get_top_marker_gene_names(daf; markers_count = 1) ===
              daf_get_top_marker_gene_names(daf; markers_count = 1)
        @test daf_get_skeleton_gene_names(daf) === daf_get_skeleton_gene_names(daf)

        set_matrix!(
            daf,
            "gene",
            "gene",
            "correlation_between_markers",
            Float32[1.0 0.5 -0.3; 0.5 1.0 0.2; -0.3 0.2 1.0],
        )
        @test daf_get_gene_markers_correlation_vector(daf; gene = "A") == Float32[1.0, 0.5, -0.3]
        @test daf_get_most_correlated_gene_indices(daf; gene = "A", genes_count = 100) == [2]
        @test daf_get_most_correlated_gene_indices(daf; gene = "A", genes_count = 100, is_anti_correlated = true) == [3]
        @test daf_get_most_correlated_gene_indices(daf; gene = "B", genes_count = 100) == [1, 3]
        @test daf_get_most_correlated_gene_indices(daf; gene = "B", genes_count = 1) == [1]
        @test daf_get_most_correlated_gene_indices(daf; gene = "B", genes_count = 100, is_anti_correlated = true) ==
              Int[]
        @test daf_get_most_correlated_gene_names(daf; gene = "B", genes_count = 100) == ["A", "C"]
        @test daf_get_most_correlated_gene_names(daf; gene = "A", genes_count = 100, is_anti_correlated = true) == ["C"]
        @test daf_get_gene_markers_correlation_vector(daf; gene = "B") == Float32[0.5, 1.0, 0.2]
        return nothing
    end

    # A pertinent marker is a marker which isn't lateral. Through a broken `via` chain, it is the `empty_value`.
    nested_test("pertinent_markers") do
        set_vector!(daf, "gene", "is_marker", [true, true, false])
        set_vector!(daf, "gene", "is_lateral", [false, true, false])
        @test daf_get_is_pertinent_marker_vector(daf) == [true, false, false]
        @test daf_get_is_pertinent_marker_vector(daf; entries = ["A", "B"]) == [true, false]
        @test daf_get_pertinent_marker_gene_indices(daf) == [1]
        @test daf_get_pertinent_marker_gene_indices(daf) === daf_get_pertinent_marker_gene_indices(daf)
        @test daf_get_pertinent_marker_gene_names(daf) == ["A"]
        @test daf_get_pertinent_marker_gene_names(daf) === daf_get_pertinent_marker_gene_names(daf)

        add_axis!(daf, "module", ["P", "Q"])
        set_vector!(daf, "module", "gene", ["A", ""])
        @test daf_get_is_pertinent_marker_vector(daf; axis = "module", via = ["gene"]) == [true, false]
        @test daf_get_is_pertinent_marker_vector(daf; axis = "module", via = ["gene"], empty_value = true) ==
              [true, true]
        return nothing
    end

    # Two groups of metacells, pooled. The X group is M1 and M2, and the Y group is M3 and M4.
    nested_test("differential_expression") do
        set_matrix!(
            daf,
            "gene",
            "metacell",
            "UMIs",
            UInt32[
                10 20 30 40
                40 30 20 10
                0 5 0 5
            ],
        )
        set_vector!(daf, "metacell", "total_UMIs", UInt32[100, 200, 300, 400])
        set_vector!(daf, "gene", "is_marker", [true, true, true])
        set_vector!(daf, "gene", "is_lateral", [false, true, false])
        x_UMIs = UInt64[30, 70, 5]
        y_UMIs = UInt64[70, 30, 5]
        x_fraction = Float32.(x_UMIs ./ 300)
        y_fraction = Float32.(y_UMIs ./ 700)
        regularization = Float32(GENE_FRACTION_REGULARIZATION_FOR_GRAPHS)
        fold = log2.((y_fraction .+ regularization) ./ (x_fraction .+ regularization))
        q_value = MetacellsGraphs.DataSources.chi_squared(x_UMIs, y_UMIs)[:, 3]

        # Gene C has only 10 UMIs in both groups, fewer than the 40 of `MIN_SIGNIFICANT_GENE_UMIS`.
        nested_test("()") do
            report = daf_get_differential_expression_report(daf; x_entries = ["M1", "M2"], y_entries = ["M3", "M4"])
            @test report.gene == ["A", "B"]
            @test report.x_UMIs == x_UMIs[1:2]
            @test report.y_UMIs == y_UMIs[1:2]
            @test report.x_fraction == x_fraction[1:2]
            @test report.y_fraction == y_fraction[1:2]
            @test report.fold == fold[1:2]
            @test report.q_value == q_value[1:2]
            @test report.is_lateral == [false, true]
            @test is_read_only_array(report.fold)
            @test daf_get_differential_expression_report(daf; x_entries = ["M1", "M2"], y_entries = ["M3", "M4"]) ===
                  report
            return nothing
        end

        # The q values are corrected over all the genes, so they don't change when fewer genes are reported.
        nested_test("genes") do
            report = daf_get_differential_expression_report(
                daf;
                x_entries = [true, true, false, false],
                y_entries = [3, 4],
                genes = ["B", "C"],
                min_significant_gene_UMIs = 10,
            )
            @test report.gene == ["B", "C"]
            @test report.fold == fold[2:3]
            @test report.q_value == q_value[2:3]
            return nothing
        end

        # The UMIs of each gene, pooled over some of the metacells (all of them by default).
        nested_test("pooled_UMIs") do
            @test daf_get_pooled_UMIs_vector(daf) == UInt64[100, 100, 10]
            @test daf_get_pooled_UMIs_vector(daf; pooled_entries = ["M1", "M4"], entries = ["C", "A"]) == UInt64[5, 50]
            @test daf_get_pooled_UMIs_vector(daf; pooled_entries = [true, false, false, true]) == UInt64[50, 50, 5]
            @test daf_get_pooled_UMIs_vector(daf; entries = ["C", "A"]) == UInt64[10, 100]

            # A repeated get returns the same vector, pooled over all the metacells or some of them.
            @test daf_get_pooled_UMIs_vector(daf) === daf_get_pooled_UMIs_vector(daf)
            @test daf_get_pooled_UMIs_vector(daf; pooled_entries = ["M1", "M4"], entries = ["C", "A"]) ===
                  daf_get_pooled_UMIs_vector(daf; pooled_entries = ["M1", "M4"], entries = ["C", "A"])
            return nothing
        end

        # Sparse UMIs (as of cells) are pooled over their nonzeros, to the same sums.
        nested_test("sparse") do
            sparse_UMIs = sparse(UInt32[
                10 20 30 40
                40 30 20 10
                0 5 0 5
            ])
            set_matrix!(daf, "gene", "metacell", "UMIs", sparse_UMIs; overwrite = true)
            @test daf_get_pooled_UMIs_vector(daf) == UInt64[100, 100, 10]
            @test daf_get_pooled_UMIs_vector(daf; pooled_entries = ["M1", "M4"], entries = ["C", "A"]) == UInt64[5, 50]
            report = daf_get_differential_expression_report(daf; x_entries = ["M1", "M2"], y_entries = ["M3", "M4"])
            @test report.x_UMIs == x_UMIs[1:2]
            @test report.y_UMIs == y_UMIs[1:2]
            return nothing
        end

        # The fraction of each gene, pooled over some of the metacells, is the report's fraction of its group.
        nested_test("pooled_fraction") do
            @test daf_get_pooled_fraction_vector(daf; pooled_entries = ["M1", "M2"]) == x_fraction
            @test daf_get_pooled_fraction_vector(daf; pooled_entries = [3, 4], entries = ["B"]) == y_fraction[2:2]
            @test daf_get_pooled_fraction_vector(daf; pooled_entries = [3, 4], entries = ["B"]) ===
                  daf_get_pooled_fraction_vector(daf; pooled_entries = [3, 4], entries = ["B"])

            graph = points_graph()
            daf_fill_pooled_fraction!(x_axis_vector_fields(graph), daf; pooled_entries = ["M1", "M2"])
            @test graph.data.x.title == "pooled percent"
            return nothing
        end

        nested_test("!x") do
            @test_throws "the X entries of the metacell are empty" daf_get_differential_expression_report(
                daf;
                x_entries = String[],
                y_entries = ["M3", "M4"],
            )
            return nothing
        end

        nested_test("shared") do
            @test_throws "the X and Y entries share the metacell: M2" daf_get_differential_expression_report(
                daf;
                x_entries = ["M1", "M2"],
                y_entries = ["M2", "M3"],
            )
            return nothing
        end

        # The same report from the pooled UMIs in hand, as an `AnnData` gives them.
        nested_test("of_UMIs") do
            UMIs_data = (;
                gene_names = ["A", "B", "C"],
                x_UMIs_per_gene = x_UMIs,
                y_UMIs_per_gene = y_UMIs,
                x_total_UMIs = 300,
                y_total_UMIs = 700,
                is_lateral_per_gene = [false, true, false],
                is_marker_per_gene = [true, true, true],
            )

            nested_test("()") do
                report = get_differential_expression_report_of_UMIs(; UMIs_data...)
                @test report ==
                      daf_get_differential_expression_report(daf; x_entries = ["M1", "M2"], y_entries = ["M3", "M4"])
                return nothing
            end

            # Left out, the `genes` are the marker genes.
            nested_test("markers") do
                report = get_differential_expression_report_of_UMIs(;
                    UMIs_data...,
                    is_marker_per_gene = [false, true, true],
                    min_significant_gene_UMIs = 10,
                )
                @test report.gene == ["B", "C"]
                return nothing
            end

            nested_test("genes") do
                for genes in (["B", "C"], [2, 3], [false, true, true])
                    report = get_differential_expression_report_of_UMIs(;
                        UMIs_data...,
                        genes,
                        min_significant_gene_UMIs = 10,
                    )
                    @test report.gene == ["B", "C"]
                    @test report.q_value == q_value[2:3]
                end
                return nothing
            end
        end
    end

    nested_test("entry_masks") do
        add_axis!(daf, "type", ["X", "Y"])
        set_vector!(daf, "metacell", "type", ["X", "X", "Y", "Y"])
        set_vector!(daf, "block", "type", ["X", "Y"])
        # The neighborhood of `B1` is itself, and that of `B2` is both blocks.
        set_matrix!(daf, "block", "block", "is_in_neighborhood", [true true; false true])
        # The environment of `B1` is `M1` to `M3`, and that of `B2` is `M3` and `M4`.
        set_matrix!(daf, "metacell", "block", "is_in_environment", [true false; true false; true true; false true])

        nested_test("categories") do
            @test daf_get_is_in_categories_vector(daf; axis = "metacell", property = "type", categories = ["X"]) ==
                  [true, true, false, false]
            @test daf_get_is_in_categories_vector(daf; axis = "block", property = "type", categories = ["X", "Y"]) ==
                  [true, true]
            @test_throws "unknown type: Z" daf_get_is_in_categories_vector(
                daf;
                axis = "metacell",
                property = "type",
                categories = ["Z"],
            )
            return nothing
        end

        nested_test("neighborhood") do
            @test daf_get_is_in_neighborhood_vector(daf; axis = "block", block = "B1") == [true, false]
            @test daf_get_is_in_neighborhood_vector(daf; block = "B1") == [true, true, false, false]
            @test daf_get_is_in_neighborhood_vector(daf; block = "B2") == [true, true, true, true]
            return nothing
        end

        nested_test("environment") do
            @test daf_get_is_in_environment_vector(daf; block = "B1") == [true, true, true, false]
            add_axis!(daf, "cell", ["C1", "C2"])
            set_vector!(daf, "cell", "metacell", ["M1", "M4"])
            @test daf_get_is_in_environment_vector(daf; axis = "cell", block = "B1") == [true, false]
            @test_throws "an environment is a set of metacells" daf_get_is_in_environment_vector(
                daf;
                axis = "block",
                block = "B1",
            )
            return nothing
        end

        # Masks combine, and pick the entries of another data source.
        nested_test("entries") do
            is_shown_per_metacell =
                daf_get_is_in_categories_vector(daf; axis = "metacell", property = "type", categories = ["Y"]) .&
                daf_get_is_in_environment_vector(daf; block = "B1")
            @test daf_get_axis_entries_vector(daf; axis = "metacell", entries = is_shown_per_metacell) == ["M3"]
            return nothing
        end

        return nothing
    end

    nested_test("gene_correlation") do
        # The base is the repository the blocks come from, and the other repository holds the same genes correlated
        # over the same base blocks. Gene `A` improves in `B1` and degrades in `B2`.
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
        add_axis!(base_daf, "base_block", ["B1", "B2"])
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
            graph = points_graph()
            daf_fill_gene_correlation!(points_entities(graph), base_daf; gene = "A", title = "base correlation")
            daf_fill_gene_correlation!(points_entities(graph), daf; gene = "A")
            @test graph.data.points.entities.names == ["B1", "B2"]
            @test hover_lines_texts(graph.data.points.entities.hover_lines)[1] ==
                  "base correlation: 0.300<br>correlation: 0.400"
            return nothing
        end

        nested_test("is_correlated") do
            @test daf_get_gene_is_correlated_vector(base_daf; gene = "C") == [true, false]
            @test_throws "no base_block correlates the gene: B" daf_get_gene_is_correlated_vector(base_daf; gene = "B")
            return nothing
        end

        nested_test("change") do
            nested_test("axis") do
                graph = points_graph()
                sharpened_fill_gene_correlation_change!(x_axis_vector_fields(graph); daf, base_daf, gene = "A")
                @test isapprox(graph.data.x.vector, Float32[0.1, -0.1])
                @test graph.data.x.title == "correlation change"
                return nothing
            end

            nested_test("colors") do
                graph = points_graph()
                sharpened_fill_gene_correlation_change!(points_colors_vector_fields(graph); daf, base_daf, gene = "A")
                @test isapprox(graph.data.points.colors.vector, Float32[0.1, -0.1])
                @test graph.data.points.colors.title == "correlation change"
                @test graph.configuration.points.colors.legend.show
                return nothing
            end
        end
    end

    nested_test("frame") do
        frame = DataFrame(; gene = ["A", "B"], imp_f = [0.75, 0.25], lat = [false, true])

        nested_test("vector") do
            graph = bars_graph()
            gene_report_fill_column_vector_data!(
                values_axis_vector_fields(graph),
                frame;
                column = "imp_f",
                title = "improved",
            )
            @test graph.data.values.vector == [0.75, 0.25]
            @test hover_lines_texts(graph.data.bars.hover_lines) == ["improved: 0.750", "improved: 0.250"]

            # A frame has no one column which identifies its rows, so say which one does.
            @test graph.data.bars.names === nothing
            gene_report_fill_column_names_data!(bars_entities(graph), frame; column = "gene")
            @test graph.data.bars.names == ["A", "B"]
            return nothing
        end

        nested_test("hover_format") do
            graph = bars_graph()
            gene_report_fill_column_vector_data!(
                values_axis_vector_fields(graph),
                frame;
                column = "imp_f",
                title = "improved",
                hover_format = percent_format(; digits = 1),
            )
            @test graph.data.values.vector == [0.75, 0.25]
            @test hover_lines_texts(graph.data.bars.hover_lines) == ["improved: 75.0%", "improved: 25.0%"]
            return nothing
        end

        nested_test("annotation") do
            graph = bars_graph()
            index = add_annotation!(graph)
            gene_report_fill_column_boolean_annotation!(
                annotations_colors_vector_fields(graph; index),
                frame;
                column = "lat",
                title = "is lateral",
            )
            @test graph.data.annotations[1].values.vector == ["false", "true"]
            @test graph.data.annotations[1].values.title == "is lateral"
            return nothing
        end
    end

    nested_test("module_regulators") do
        frame = DataFrame(;
            imp_no_mod_f = [0.25, 1.0],
            imp_reg1 = ["B", ""],
            imp_reg1_f = [0.4, 0.0],
            imp_reg2 = ["", ""],
            imp_reg2_f = [0.0, 0.0],
        )

        # A side which gives a gene fewer regulators than asked for pads with empty names, which are left out.
        nested_test("()") do
            hovers = gene_report_get_module_regulators_hovers(
                frame;
                prefix = "imp",
                side_name = "improved",
                regulators_count = 2,
            )
            @test hovers[1] == "improved cells in no module: 25.0%<br>improved cells in module with B: 40.0%"
            @test hovers[2] == "improved cells in no module: 100.0%"
            return nothing
        end

        nested_test("fill") do
            # The lines carry their own labels, so nothing is prefixed to them.
            nested_test("entities") do
                entities = VectorEntitiesData()
                gene_report_fill_module_regulators_hovers!(
                    entities,
                    frame;
                    prefix = "imp",
                    side_name = "improved",
                    regulators_count = 2,
                )
                @test hover_lines_texts(entities.hover_lines)[1] ==
                      "improved cells in no module: 25.0%<br>improved cells in module with B: 40.0%"
                return nothing
            end

            # A hovers fill writes only the hover line, so the values part of the sinks is left as it is.
            nested_test("values") do
                graph = points_graph()
                gene_report_fill_module_regulators_hovers!(
                    points_colors_vector_fields(graph),
                    frame;
                    prefix = "imp",
                    side_name = "improved",
                    regulators_count = 2,
                )
                @test graph.data.points.colors.vector === nothing
                @test hover_lines_texts(graph.data.points.entities.hover_lines) == [
                    "improved cells in no module: 25.0%<br>improved cells in module with B: 40.0%",
                    "improved cells in no module: 100.0%",
                ]
                return nothing
            end

            nested_test("!matrix") do
                sinks = entries_matrix_fields(heatmap_graph())
                @test_throws "into a matrix sink: MatrixTitledData" gene_report_fill_module_regulators_hovers!(
                    sinks,
                    frame;
                    prefix = "imp",
                    side_name = "improved",
                    regulators_count = 2,
                )
                return nothing
            end
        end
    end

    # The colors of correlations follow the range of the values, which always includes zero, and zero is white.
    nested_test("correlation_colors") do
        nested_test("mixed") do
            graph = points_graph()
            put_correlation_configuration!(points_colors_vector_fields(graph); values = [-0.2, 0.5, 0.8])
            @test graph.configuration.points.colors.palette.values == [-0.2, 0, 0.8]
            @test graph.configuration.points.colors.palette.colors ==
                  ["rgb(5,10,172)", "rgb(255,255,255)", "rgb(178,10,28)"]
            @test graph.configuration.points.colors.scale.minimum == -0.2f0
            @test graph.configuration.points.colors.scale.maximum == 0.8f0
            return nothing
        end

        nested_test("positive") do
            graph = points_graph()
            put_correlation_configuration!(points_colors_vector_fields(graph); values = [0.3, 0.6, NaN])
            @test graph.configuration.points.colors.palette.values == [0, 0.6]
            @test graph.configuration.points.colors.palette.colors == ["rgb(255,255,255)", "rgb(178,10,28)"]
            @test graph.configuration.points.colors.scale.minimum == 0
            return nothing
        end

        nested_test("zero") do
            graph = points_graph()
            put_correlation_configuration!(points_colors_vector_fields(graph); values = [0.0, 0.0])
            @test graph.configuration.points.colors.scale.minimum == -1
            @test graph.configuration.points.colors.scale.maximum == 1
            return nothing
        end
    end

    nested_test("correlation") do
        set_vector!(daf, "gene", "correlation_between_cells_and_punctuated_metacells", Float32[0.5, -0.1, 0.2])

        nested_test("generic") do
            graph = heatmap_graph()
            index = add_rows_annotation!(graph)
            daf_fill_correlation!(
                rows_annotations_colors_vector_fields(graph; index),
                daf;
                axis = "gene",
                property = "correlation_between_cells_and_punctuated_metacells",
            )
            @test graph.data.rows.annotations[1].values.vector == Float32[0.5, -0.1, 0.2]
            @test isapprox(graph.data.rows.annotations[1].colors.scale.minimum, -0.1)
            @test isapprox(graph.data.rows.annotations[1].colors.scale.maximum, 0.5)
            return nothing
        end

        # Every keyword of the correlation bucket passes through a generated data source.
        nested_test("keywords") do
            graph = heatmap_graph()
            index = add_rows_annotation!(graph)
            daf_fill_correlation_between_cells_and_punctuated_metacells!(
                rows_annotations_colors_vector_fields(graph; index),
                daf;
                axis = "gene",
                entries = ["A", "C"],
                via = nothing,
                title = "correlation!",
                empty_value = 0,
                show_legend = false,
            )
            @test graph.data.rows.annotations[1].values.vector == Float32[0.5, 0.2]
            @test graph.data.rows.annotations[1].values.title == "correlation!"
            @test !graph.data.rows.annotations[1].colors.legend.show
            @test graph.data.rows.annotations[1].colors.scale.minimum == 0
            @test daf_get_correlation_between_cells_and_punctuated_metacells_vector(daf) == Float32[0.5, -0.1, 0.2]
            return nothing
        end
    end

    # A sparse flag is put as a dense vector of strings, since `SparseArrays` doesn't support strings.
    nested_test("put_sparse_boolean_values") do
        graph = heatmap_graph()
        put_boolean_values!(
            rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)),
            sparsevec([2], [true], 2);
            name_per_entry = ["a", "b"],
        )
        @test graph.data.rows.annotations[1].values.vector == ["false", "true"]
        @test !issparse(graph.data.rows.annotations[1].values.vector)
        return nothing
    end

    # The put of each display bucket takes only data already in hand: the values, the names and (for a category) the
    # palette, wherever they came from.
    nested_test("put_values") do
        graph = heatmap_graph()
        put_size_values!(
            rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)),
            [1, 2];
            name_per_entry = ["a", "b"],
        )
        put_boolean_values!(
            rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)),
            [true, false];
            name_per_entry = ["a", "b"],
        )
        put_correlation_values!(
            rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)),
            [0.5, -0.5];
            name_per_entry = ["a", "b"],
        )
        put_category_values!(
            rows_annotations_colors_vector_fields(graph; index = add_rows_annotation!(graph)),
            ["X", ""];
            name_per_entry = ["a", "b"],
            palette = CategoricalPalette(; categories = ["X", ""], colors = ["red", EMPTY_CATEGORY_COLOR]),
        )
        @test graph.data.rows.entities.names == ["a", "b"]
        @test graph.data.rows.annotations[1].values.vector == [1, 2]
        @test graph.data.rows.annotations[2].values.vector == ["true", "false"]
        @test graph.data.rows.annotations[3].colors.scale.minimum == -0.5
        @test palette_pairs(graph.data.rows.annotations[4].colors.palette) == ["X" => "red", "" => EMPTY_CATEGORY_COLOR]
        return nothing
    end

    # A put leaves alone the leaves it doesn't write: a view whose configuration it ignores, and a leaf of the other
    # kind (data or configuration). A value per entry put into a matrix is an error.
    nested_test("leaves") do
        points = points_graph()
        heatmap = heatmap_graph()
        heatmap.data.entries.matrix = [1.0 2.0; 3.0 4.0]

        nested_test("ignored") do
            sizes = points_sizes_vector_fields(points)
            colors = points_colors_vector_fields(points)
            axis = x_axis_vector_fields(points)
            before = string(points.configuration)

            put_boolean_configuration!(axis)
            put_category_configuration!(axis, CategoricalPalette(; categories = ["X"], colors = ["red"]))
            put_coordinates_configuration!(colors)
            put_expression_level_configuration!(sizes)
            put_correlation_configuration!(sizes; values = [0.5, -0.5])
            put_fold_configuration!(axis)

            @test string(points.configuration) == before
            return nothing
        end

        nested_test("other") do
            put_size_configuration!(points.data.x)
            put_coordinates_values!(points.configuration.x_axis, Float32[1.0, 2.0])
            @test points.data.x.vector === nothing
            return nothing
        end

        # A scale given alone is configured as its bucket configures the scale of a view.
        nested_test("scale") do
            put_size_configuration!(points.configuration.x_axis.scale)
            @test points.configuration.x_axis.scale.log_regularization == 1
            put_expression_level_configuration!(points.configuration.y_axis.scale)
            @test isapprox(
                points.configuration.y_axis.scale.log_regularization,
                GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
            )
            @test points.configuration.y_axis.scale.percent
            return nothing
        end

        # A vector without a title takes the values alone.
        nested_test("untitled") do
            put_coordinates_values!(heatmap.data.columns.arrangement.order_by, Float32[1.0, 2.0])
            @test heatmap.data.columns.arrangement.order_by.vector == Float32[1.0, 2.0]
            return nothing
        end

        nested_test("mismatched") do
            @test_throws "can't put a value per entity into a matrix sink: MatrixTitledData" put_size_values!(
                entries_matrix_fields(heatmap),
                Float32[1.0, 2.0],
            )
            return nothing
        end
    end

    nested_test("memoized") do
        memoized = MetacellsGraphs.DataSources.memoized
        memoized_results = MetacellsGraphs.DataSources.MEMOIZED_RESULTS
        empty!(memoized_results)
        n_computes = Ref(0)

        function scaled(values::AbstractVector, factor::Integer)::AbstractVector
            return memoized(scaled, (values,), (factor,)) do
                n_computes[] += 1
                return values .* factor
            end
        end

        values = [1, 2]
        first_scaled = scaled(values, 2)
        @test first_scaled == [2, 4]
        @test is_read_only_array(first_scaled)

        nested_test("same") do
            @test scaled(values, 2) === first_scaled
            @test n_computes[] == 1
            return nothing
        end

        nested_test("arguments") do
            @test scaled(values, 3) == [3, 6]
            @test n_computes[] == 2
            return nothing
        end

        nested_test("inputs") do
            @test scaled(copy(values), 2) !== first_scaled
            @test n_computes[] == 2
            return nothing
        end

        nested_test("wrapper") do
            read_only_values = SparseArrays.ReadOnly(values)
            @test scaled(read_only_values, 2) === scaled(read_only_values, 2)
            @test n_computes[] == 2
            return nothing
        end

        # An immutable array which wraps nothing (as a Python array) is held as is.
        nested_test("immutable") do
            @test scaled(1:2, 2) === scaled(1:2, 2)
            @test n_computes[] == 2
            return nothing
        end

        nested_test("read_only") do
            @test memoized(() -> first_scaled, scaled, (values,), (0,)) === first_scaled
            return nothing
        end

        nested_test("collected") do
            function scale_temporary()::Nothing
                scaled([3, 4], 2)
                return nothing
            end
            scale_temporary()
            @test length(memoized_results) == 2
            GC.gc()
            @test scaled(values, 2) === first_scaled
            @test length(memoized_results) == 1
            return nothing
        end

        nested_test("count") do
            for factor in 1:128
                scaled(values, factor)
            end
            @test n_computes[] == 128
            @test scaled(values, 2) === first_scaled
            scaled(values, 129)
            @test n_computes[] == 129
            scaled(values, 1)
            @test n_computes[] == 130
            return nothing
        end
    end
end
